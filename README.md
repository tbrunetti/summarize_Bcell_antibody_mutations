# summarize_Bcell_antibody_mutations
Extracts IGHV4-34 from VDJ 10x single cell data and summarizes somatic mutations from germline inference in the heavy chain



## Installation and Setup


## Usage
**STEP0: Run mixcr**
```{bash}
sbatch \
    --export=ALL,license="/path/to/mi.license",sif_image="/path/to/mixcr.sif",r1_fastq="/path/to/R1.fastq.gz",r2_fastq="/path/to/R2.fastq.gz",outdir="/path/to/output/",outname_prefix="4_HC_61_mixcr_results" \
    mixcr_vdj_alignment_and_mutation_finder.sh
```

**STEP1: Run VDJ rscript**
```{r}
Rscript extract_vdj_regions_updated_refined_10272026.R \
   --filtered_contigs_10x /path/to/10x_generated/filtered_contig_annotations.csv \
   --mixbcr_clones /path/to/mixcr_bcr_results.clones.tsv \
   --outname 1_APDS2_IMMB
```

## Output files
