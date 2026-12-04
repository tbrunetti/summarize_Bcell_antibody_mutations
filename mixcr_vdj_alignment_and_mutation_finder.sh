#!/bin/bash

#SBATCH --nodes=1 # use one node
#SBATCH --time=02:30:00 # 1 hour 30 min for a single sample
#SBATCH --account=amc-general # normal, amc, long, mem (use mem when using the amem partition)
#SBATCH --partition=acpu # amilian, ami100, aa100, amem, amc
#SBATCH --qos=cpu-normal
#SBATCH --ntasks=25 # total processes/threads
#SBATCH --job-name=bcr_clones
#SBATCH --mem=100G # suffix K,M,G,T can be used with default to M
#SBATCH --output=slurm_startup_%J.log
#SBATCH --error=slurm_startup_%J.err

# load singularity or apptainer
module purge
module load singularity/3.6.4

# add singularity bind point so can access data outside of the directory
export APPTAINER_BIND="/scratch/alpine/${USER}"
export JAVA_TOOL_OPTIONS="-Djava.awt.headless=true" # if generating PDFs, run without a graphical display env.  i.e. error with graphics is usually: ava.lang.UnsatisfiedLinkError: /usr/lib/jvm/java-17-amazon-corretto/lib/libawt_xawt.so: libXext.so.6: cannot open shared object file: No such file or directory but won't affect results, just affects PDF generation for visuals

###########################################################################################
########## parameters updated from command line variables - DO NOT TOUCH/UPDATE! ##########
###########################################################################################
license="${license:?Specify Gurobi license file}"
sif_image="${sif_image:?Specify singularity image for mixcr}"
r1_fastq="${r1_fastq:?Specify R1 fastq of 10x scRNAseq VDJ sequencing file}"
r2_fastq="${r2_fastq:?Specify R2 fastq of 10x scRNAseq VDJ sequencing file}"
outdir="${outdir:?Specify outdir path - if it does not exist it will be created}"
outname_prefix="${outname_prefix:?Specify an output prefix name to prepend to output files and results}"

outdir="${outdir%/}/" # ${.....%/} removes a trailing / if one exists. The / outside the curly braces appends a trailing slash.
outname_prefix="${outdir}"${outname_prefix}

# make directory
if [ -d "${outdir}" ]; then
	echo "Directory exists. Checking if empty..."
	if [ -n "$(find "$DIR" -maxdepth 0 -empty)" ]; then
		echo "Directory is empty. Continuing to with pipeline!"
	else
		echo "ERROR! Directory is not empty - must be empty in order to proceed with pipeline." >$2
		exit 1
	fi
else
	echo "Directory does not exist.  Making directory."
	mkdir -p ${outdir}
fi

# Redirect stdout and stderr to sample-specific log files
exec > "${outname_prefix}_${SLURM_JOB_ID}.log"
exec 2> "${outname_prefix}_${SLURM_JOB_ID}.err"

# define new varaiable calculations for dynamic memory and thread use in code
threads=$((${SLURM_NTASKS} * 3)) # set threads to be 3x the number of cores available; the second set of () inside the command expansion is b/c () is required for actual arithmetic
mem_mb="${SLURM_MEM_PER_NODE}"
java_mem_mb=$((mem_mb * 90 / 100)) # # Allocate 90% of SLURM memory to Java heap




echo "####################### RESOURCES ALLOCATED #######################"
echo "Cores: ${SLURM_NTASKS}"
echo "Threads: ${threads}"
echo "Allocated memory: ${mem_mb} MB"
echo "Java heap memory: ${java_mem_mb} MB"


echo -e "######################## STARTING PIPELINE ########################\n"
echo -e "----- STEP0: Running alignment -----\n"
# align - .vdjca output
# --save-reads needs to be set in order to extract and save reads that aligned; using mixcr analyze does not allow for this option
apptainer run \
	--env MI_LICENSE_FILE=${license} ${sif_image} mixcr -Xmx"${java_mem_mb}"m align \
	--threads ${threads} \
        --species hsa \
	--preset 10x-vdj-bcr \
        --save-reads \
	--verbose \
	--report ${outname_prefix}.alignments.report.txt \
	--json-report ${outname_prefix}.alignments.report.json \
        ${r1_fastq} \
        ${r2_fastq} \
        ${outname_prefix}.alignments.vdjca

echo -e "----- STEP1: Running refineTagsAndSort -----\n"
apptainer run --env MI_LICENSE_FILE=${license} ${sif_image} mixcr -Xmx"${java_mem_mb}"m refineTagsAndSort \
	${outname_prefix}.alignments.vdjca \
	${outname_prefix}.refined.vdjca

echo -e "----- STEP2: Running partial assembly -----\n"
# assemble partial - .vdjca output
apptainer run --env MI_LICENSE_FILE=${license} ${sif_image} mixcr -Xmx"${java_mem_mb}"m assemblePartial \
	--report ${outname_prefix}.assemblePartial.report.txt \
	--json-report ${outname_prefix}.assemblePartial.report.json \
	${outname_prefix}.refined.vdjca \
	${outname_prefix}.assemblePartial.vdjca

echo -e "----- STEP3: Running assembly on partial assembly -----\n"
# assemble - .clna output
apptainer run --env MI_LICENSE_FILE=${license} ${sif_image} mixcr -Xmx"${java_mem_mb}"m assemble \
	--report ${outname_prefix}.assemble.report.txt \
	--json-report ${outname_prefix}.assemble.report.json \
	${outname_prefix}.assemblePartial.vdjca \
	${outname_prefix}.clna

echo -e "----- STEP4: Running contig assembly -----\n"
# assemble contigs = contig.clns output
apptainer run --env MI_LICENSE_FILE=${license} ${sif_image} mixcr -Xmx"${java_mem_mb}"m assembleContigs \
	--report ${outname_prefix}.assembleContigs.report.txt \
	--json-report ${outname_prefix}.assembleContigs.report.json \
	--threads ${threads} \
	${outname_prefix}.clna \
	${outname_prefix}.contigs.clns


##########################################
###### OPTIONAL STEP5A: findAlleles ######
##########################################
## Explanation from Claude AI paired with MiXCR documentation
## Only useful if:
##  * high polyclonality is expected in a single sample (lots of divesity, which is not usually the case in cell lines)
##  * or mutiple timepoints in a single donor that can add lots of diversity
##
## the requirement is many independent clonotypes using the same V gene, which can come from either a polyclonal sample,
## multiple time points, or both. Multiple donors would also work but you'd typically run findAlleles per-donor
## since alleles are personal.
##
## From MiXCR documentation:
## By default, all build-it MiXCR reference libraries have a single 00 allele for each gene
## (e.g. IGHV7-4-100, IGHV3-4700 etc.). Because it is quite complicated to distinguish a true allelic
## variant from sample preparation errors or hypermutations (for B cells),including those in hot
## spot positions, MiXCR uses a dedicated algorithm that looks at the presence of certain gene sequence
## across multiple different clones from the same organism to validate allelic variants with sufficient
## statistical significance. mixcr findAlleles finds V- and J-gene allelic variants in a given sample(s),
## creates a new repseq.io reference library and re-aligns clonotypes against it, inferring alleles
## in place of original 00.
##
###### UNCOMMENT BELOW TO RUN STEP5A ######
# echo -e "----- STEP5A: Generate clone TSV files per chain -----\n"
#
# apptainer run --env MI_LICENSE_FILE=${license} ${sif_image} mixcr findAlleles \
#  	--report ${outname_prefix}.assembleContigs.report.txt \
#	--json-report ${outname_prefix}.assembleContigs.report.json \
#	--export-alleles-mutations allele_stats.tsv \
#    donor1_t1.clns donor1_t2.clns donor1_t3.clns # notice you need multiple time points or high polyclonality within one sample
######## UNCOMMENT END FOR STEP5A ########


echo -e "----- STEP5: Generate clone TSV files -----\n"

apptainer run --env MI_LICENSE_FILE=${license} ${sif_image} mixcr exportClones \
        --drop-default-fields \
	--export-productive-clones-only \
        --split-by-tags Cell \
        -tag cell \
        -cellGroup \
        -uniqueTagCount Molecule \
        -uniqueTagFraction Molecule \
	-cloneId \
        -readCount \
        -readFraction \
        -rankByReads \
        -cellGroup \
        -cellId \
        -tags Cell \
        -uniqueTagCount Cell \
        -uniqueTagFraction Cell \
        -chains \
        -topChains \
        -isotype \
        -targets \
        -targetSequences \
        -vHit \
        -dHit \
        -jHit \
        -cHit \
        -vGene \
        -dGene \
        -jGene \
        -cGene \
        -vFamily \
        -dFamily \
        -jFamily \
        -cFamily \
        -vHitScore \
        -dHitScore \
        -jHitScore \
        -cHitScore \
        -vHitsWithScore \
        -dHitsWithScore \
        -jHitsWithScore \
        -cHitsWithScore \
        -vAlignments \
        -dAlignments \
        -jAlignments \
        -cAlignments \
        -vIdentityPercents \
        -dIdentityPercents \
        -jIdentityPercents \
        -cIdentityPercents \
        -vBestIdentityPercent \
        -dBestIdentityPercent \
        -jBestIdentityPercent \
        -cBestIdentityPercent \
        -allNFeatures \
        -allAAFeatures \
        -allNFeaturesImputed \
        -allAAFeaturesImputed \
        -allNLength \
        -allAALength \
        -allNMutations \
        -allAAMutations \
        -allNMutationsCount \
        -allAAMutationsCount \
        -allMutationsDetailed \
        -allPositions \
        -allPositionsInReference \
        -defaultAnchorPoints \
	-nFeature L1 germline \
	-nFeature L2 germline \
	-aaFeature L1 germline \
	-aaFeature L2 germline \
	-nFeature VRegion germline \
	-aaFeature VRegion germline \
	-nFeature JRegion germline \
	-aaFeature JRegion germline \
	-nFeature FR1 germline \
	-aaFeature FR1 germline \
	-nFeature FR2 germline \
	-aaFeature FR2 germline \
	-nFeature FR3 germline \
	-aaFeature FR3 germline \
	-nFeature FR4 germline \
	-aaFeature FR4 germline \
	-nFeature CDR1 germline \
	-aaFeature CDR1 germline \
	-nFeature CDR2 germline \
	-aaFeature CDR2 germline \
	${outname_prefix}.contigs.clns \
        ${outname_prefix}.clones.tsv


echo -e "----- STEP5B: Export assembled BCR sequences in AIRR format -----\n"

apptainer run --env MI_LICENSE_FILE=${license} ${sif_image} \
    mixcr exportAirr \
    ${outname_prefix}.contigs.clns \
    ${outname_prefix}.airr.tsv



echo -e "----- STEP6: Generate QC metrics -----\n"

# Text-based QC summary (pass/warn/fail checks) - reads from the .clns reports
apptainer run --env MI_LICENSE_FILE=${license} ${sif_image} mixcr exportReports \
    --json \
    ${outname_prefix}.contigs.clns \
    ${outname_prefix}.qc_reports.json

# Tabular summary of key report metrics across pipeline stages
apptainer run --env MI_LICENSE_FILE=${license} ${sif_image} mixcr exportReportsTable \
    -fileName \
    -totalReads \
    -successAligned \
    -overlapped \
    -droppedNoClonalSeq \
    -totalClonotypes \
    ${outname_prefix}.alignments.vdjca \
    ${outname_prefix}.contigs.clns \
    ${outname_prefix}.pipeline_summary.tsv

# Visual QC: alignment quality plot (requires .vdjca)
apptainer run --env MI_LICENSE_FILE=${license} ${sif_image} mixcr exportQc align \
    ${outname_prefix}.alignments.vdjca \
    ${outname_prefix}.qc_align.pdf

# Visual QC: chain usage plot (from final clones)
apptainer run --env MI_LICENSE_FILE=${license} ${sif_image} mixcr exportQc chainUsage \
    --hide-non-functional \
    ${outname_prefix}.contigs.clns \
    ${outname_prefix}.qc_chainUsage.pdf

# Visual QC: anchor point coverage (requires .vdjca)
apptainer run --env MI_LICENSE_FILE=${license} ${sif_image} mixcr exportQc coverage \
    ${outname_prefix}.alignments.vdjca \
    ${outname_prefix}.qc_coverage.pdf
