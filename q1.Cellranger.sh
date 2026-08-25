#version cellranger-8.0.0

cellranger count --id sample_name --transcriptome ref4singlecell_dir --disable-ui --fastqs fastq_dir --create-bam=true --sample sample_name --expect-cells 3000  --chemistry threeprime --include-introns true
