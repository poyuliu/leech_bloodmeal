mkdir reads_qza
qiime tools import \
  --type 'SampleData[PairedEndSequencesWithQuality]' \
  --input-path manifest \
  --output-path reads_qza/paired-end.qza \
  --input-format PairedEndFastqManifestPhred33


time qiime cutadapt trim-paired \
--i-demultiplexed-sequences reads_qza/paired-end.qza \
--p-cores 12 \
--p-front-f CGGTTGGGGTGACCTCGGA \
--p-front-r GCTGTTATCCCTAGGGTAACT  \
--o-trimmed-sequences reads_qza/paired-end.trimmed.qza \
--p-error-rate 0 \
--p-discard-untrimmed \
--verbose \
&> primer_trimming.log 


time qiime cutadapt trim-paired \
--i-demultiplexed-sequences reads_qza/paired-end.qza \
--p-cores 12 \
--p-front-f GCTGTTATCCCTAGGGTAACT \
--p-front-r CGGTTGGGGTGACCTCGGA  \
--o-trimmed-sequences reads_qza/paired-end.trimmed_R.qza \
--p-error-rate 0 \
--p-discard-untrimmed \
--verbose \
&> primer_trimming_R.log 


qiime demux summarize \
--i-data reads_qza/paired-end.trimmed.qza \
--o-visualization reads_qza/primer-trimmed.qzv


time qiime dada2 denoise-paired --i-demultiplexed-seqs reads_qza/paired-end.trimmed.qza \
                           --p-trunc-len-f 0 \
                           --p-trunc-len-r 0 \
                           --p-n-threads 12 \
                           --output-dir dada2_output \
                           --verbose

qiime tools export --input-path dada2_output/denoising_stats.qza --output-path dada2_output

qiime tools export --input-path dada2_output/table.qza --output-path dada2_output_exported
qiime tools export --input-path dada2_output/representative_sequences.qza --output-path dada2_output_exported
biom convert -i dada2_output_exported/feature-table.biom -o dada2_output_exported/feature-table.txt --to-tsv

cp dada2_output_exported/feature-table.txt dada2_output_exported/feature-table.1.txt
sed -i '1d' dada2_output_exported/feature-table.1.txt
sed -i -e '1 s/#OTU ID/OTU_ID/' dada2_output_exported/feature-table.1.txt


blastn -query dna-sequences.fasta -db nt -remote -max_target_seqs 1 -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore staxids sscinames" -out output.tsv


#
time qiime dada2 denoise-paired --i-demultiplexed-seqs reads_qza/paired-end.qza \
                           --p-trunc-len-f 0 \
                           --p-trunc-len-r 0 \
                           --p-n-threads 12 \
                           --output-dir dada2_output_notrim \
                           --verbose
qiime tools export --input-path dada2_output_notrim/denoising_stats.qza --output-path dada2_output_notrim

qiime tools export --input-path dada2_output_notrim/table.qza --output-path dada2_output_notrim_exported
qiime tools export --input-path dada2_output_notrim/representative_sequences.qza --output-path dada2_output_notrim_exported
biom convert -i dada2_output_notrim_exported/feature-table.biom -o dada2_output_notrim_exported/feature-table.txt --to-tsv

cp dada2_output_notrim_exported/feature-table.txt dada2_output_notrim_exported/feature-table.1.txt
sed -i '1d' dada2_output_notrim_exported/feature-table.1.txt
sed -i -e '1 s/#OTU ID/OTU_ID/' dada2_output_notrim_exported/feature-table.1.txt

#
qiime tools import \
  --type 'SampleData[SequencesWithQuality]' \
  --input-path manifest.F \
  --output-path reads_qza/R1.qza \
  --input-format SingleEndFastqManifestPhred33

qiime tools import \
  --type 'SampleData[SequencesWithQuality]' \
  --input-path manifest.R \
  --output-path reads_qza/R2.qza \
  --input-format SingleEndFastqManifestPhred33

time qiime dada2 denoise-single --i-demultiplexed-seqs reads_qza/R1.qza \
                           --p-trunc-len 0 \
                           --p-n-threads 12 \
                           --output-dir dada2_output_R1 \
                           --verbose
qiime tools export --input-path dada2_output_R1/denoising_stats.qza --output-path dada2_output_R1

qiime tools export --input-path dada2_output_R1/table.qza --output-path dada2_output_R1_exported
qiime tools export --input-path dada2_output_R1/representative_sequences.qza --output-path dada2_output_R1_exported
biom convert -i dada2_output_R1_exported/feature-table.biom -o dada2_output_R1_exported/feature-table.txt --to-tsv

cp dada2_output_R1_exported/feature-table.txt dada2_output_R1_exported/feature-table.1.txt
sed -i '1d' dada2_output_R1_exported/feature-table.1.txt
sed -i -e '1 s/#OTU ID/OTU_ID/' dada2_output_R1_exported/feature-table.1.txt

time qiime dada2 denoise-single --i-demultiplexed-seqs reads_qza/R2.qza \
                           --p-trunc-len 0 \
                           --p-n-threads 12 \
                           --output-dir dada2_output_R2 \
                           --verbose
qiime tools export --input-path dada2_output_R2/denoising_stats.qza --output-path dada2_output_R2

qiime tools export --input-path dada2_output_R2/table.qza --output-path dada2_output_R2_exported
qiime tools export --input-path dada2_output_R2/representative_sequences.qza --output-path dada2_output_R2_exported
biom convert -i dada2_output_R2_exported/feature-table.biom -o dada2_output_R2_exported/feature-table.txt --to-tsv

cp dada2_output_R2_exported/feature-table.txt dada2_output_R2_exported/feature-table.1.txt
sed -i '1d' dada2_output_R2_exported/feature-table.1.txt
sed -i -e '1 s/#OTU ID/OTU_ID/' dada2_output_R2_exported/feature-table.1.txt

#####

blastn -query leech_16S_pool_trimmed_derep.fasta -db $BLASTDB/core_nt/core_nt -out leech_16S_pool_trimmed_derep.tsv -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore staxids sscinames scomnames" -max_target_seqs 10 -num_threads 12
