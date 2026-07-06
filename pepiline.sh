#!/bin/bash
set -e
set -o pipefail

# Pipeline: Peach Pan-genome & GWAS Analysis

# 0. BUSCO - Genome and annotation completeness assessment
busco -i genome.fasta -l embryophyta_odb10 -o genome_busco -m genome -c 16

# 1. BRAKER3 - Gene annotation using RNA-seq
docker pull docker.1ms.run/teambraker/braker3:latest
docker run -d --name braker_run --user root \
  -v /data/genome:/data/genome -v /data/rnaseq:/data/rnaseq -v /data/gff:/data/gff \
  docker.1ms.run/teambraker/braker3:latest \
  bash -c "mkdir -p /tmp/braker_output && cd /tmp/braker_output && \
    braker.pl --genome=/data/genome/genome.fna --rnaseq_sets_dirs=/data/rnaseq \
    --rnaseq_sets_ids='SRR1,SRR2,SRR3' --species=peach --threads=8 --softmasking --gff3 && \
    cp -r /tmp/braker_output/* /data/gff/ && sleep infinity"

# 2. EDTA - TE library construction and annotation
EDTA.pl --genome genome.fasta --species others --step all --threads 16
RepeatMasker -lib EDTA_lib.fasta -xsmall -q -pa 16 genome.fasta

# 3. Minigraph-Cactus - Pan-genome construction
cactus-minigraph ./jsons ./samples.txt ./output.hal --reference ref.fa
vg hal2gfa output.hal > output.gfa

# 4. OrthoFinder - Orthology and phylogeny
orthofinder -f protein_sequences/ -t 16 -a 16

# 5. SNP detection - BWA + GATK
bwa index reference.fa
samtools faidx reference.fa
gatk CreateSequenceDictionary -R reference.fa

for sample in sample1 sample2 sample3; do
  bwa mem -t 16 -R "@RG\tID:${sample}\tSM:${sample}\tPL:ILLUMINA" \
    reference.fa ${sample}_1.fastq.gz ${sample}_2.fastq.gz > ${sample}.sam
  samtools sort -@ 16 -o ${sample}.sorted.bam ${sample}.sam
  samtools index ${sample}.sorted.bam
  rm ${sample}.sam

  picard MarkDuplicates I=${sample}.sorted.bam O=${sample}.dedup.bam \
    M=${sample}.metrics.txt REMOVE_DUPLICATES=true
  samtools index ${sample}.dedup.bam

  gatk HaplotypeCaller -R reference.fa -I ${sample}.dedup.bam \
    -O ${sample}.raw.vcf --native-pair-hmm-threads 16
  gatk SelectVariants -R reference.fa -V ${sample}.raw.vcf \
    --select-type-to-include SNP -O ${sample}.SNP.vcf
  gatk VariantFiltration -R reference.fa -V ${sample}.SNP.vcf \
    --filter-expression "QD < 2.0 || FS > 60.0 || MQ < 40.0 || SOR > 3.0" \
    --filter-name "SNP_filter" -O ${sample}.SNP.filtered.vcf
done

# 6. SV detection - SVIM
for sample in sample1 sample2 sample3; do
  mkdir -p ${sample}_svim_output
  svim alignment --min_sv_size 50 --max_sv_size 100000 --min_mapq 20 \
    --min_sv_support 4 --sample ${sample} ${sample}_svim_output \
    ${sample}.dedup.bam reference.fa
done
bcftools merge -o all_samples.svs.vcf *_svim_output/variants.vcf

# 7. GWAS - SV detection via vg pan-genome and association analysis
# Download SRA data
SAMPLES="SRR1 SRR2 SRR3 SRR4 SRR5"
for sra in $SAMPLES; do
  fasterq-dump $sra --split-files --progress --threads 4
done

# Generate VCF via vg pan-genome
for SAMPLE in $SAMPLES; do
  vg giraffe -Z MC.giraffe.gbz -m MC.shortread.withzip.min \
    -d MC.dist -z MC.shortread.zipcodes -p \
    -f ${SAMPLE}_1.fastq -f ${SAMPLE}_2.fastq -o gam -p > ${SAMPLE}.gam
  vg pack -x MC.giraffe.gbz -g ${SAMPLE}.gam -o ${SAMPLE}.pack
  vg call MC.giraffe.gbz -r MC.snarls -k ${SAMPLE}.pack -s ${SAMPLE} -z > ${SAMPLE}.vcf
done

# Filter VCF
vcftools --gzvcf sample.cleaned.vcf.gz \
  --max-missing 0.6 --maf 0.03 --min-meanDP 5 \
  --recode --recode-INFO-all --out filtered
bgzip filtered.recode.vcf
bcftools index filtered.recode.vcf.gz

# GWAS analysis
cat > gwas.R << 'EOF'
library(vcfR); library(ggplot2)
vcf <- read.vcfR("sample.cleaned.vcf")
info <- getFIX(vcf)
geno <- extract.gt(vcf)
num <- matrix(NA, nrow=nrow(geno), ncol=ncol(geno))
rownames(num) <- rownames(geno); colnames(num) <- colnames(geno)
for(i in 1:nrow(geno)) {
  for(j in 1:ncol(geno)) {
    gt <- geno[i,j]
    if(!is.na(gt)) {
      if(gt == "0/0") num[i,j] <- 0
      else if(gt == "0/1" || gt == "1/0") num[i,j] <- 1
      else if(gt == "1/1") num[i,j] <- 2
    }
  }
}
pheno <- read.csv("phenotype.csv", header=TRUE)
res <- data.frame()
common <- intersect(colnames(num), as.character(pheno$Sample))
for(i in 1:nrow(num)) {
  g <- as.numeric(num[i, common])
  p <- pheno[match(common, pheno$Sample), "Trait"]
  valid <- !is.na(g) & !is.na(p)
  if(sum(valid) >= 3 && length(unique(g[valid])) > 1) {
    m <- lm(p[valid] ~ g[valid])
    s <- summary(m)
    if(nrow(s$coefficients) > 1) {
      res <- rbind(res, data.frame(
        CHROM = info[i,"CHROM"], POS = as.numeric(info[i,"POS"]),
        P = s$coefficients[2,4], Beta = s$coefficients[2,1]
      ))
    }
  }
}
write.csv(res, "gwas.csv", row.names=FALSE)
res$log10p <- -log10(res$P)
p <- ggplot(res, aes(x=POS, y=log10p)) + geom_point(aes(color=CHROM), alpha=0.6) +
  geom_hline(yintercept=-log10(0.05), linetype="dashed", color="red") +
  labs(x="Position", y="-log10(p)") + theme_minimal()
ggsave("manhattan.pdf", p, width=10, height=6)
EOF
Rscript gwas.R

# 8. Synteny - Minimap2 + SyRI + plotsr
minimap2 -ax asm5 --eqx reference.fa query.fa > alignment.sam
samtools view -bS alignment.sam | samtools sort -o ref_query.bam
samtools index ref_query.bam
rm alignment.sam
syri -c ref_query.bam -r reference.fa -q query.fa -F B --prefix ref_query
plotsr --sr ref_querysyri.out --genomes genomes.txt -o synteny.pdf

# 9. BLAST against TAIR - Gene name assignment
makeblastdb -in Araport11.fasta -dbtype prot -out arabidopsis_db
blastp -query peach_proteins.faa -db arabidopsis_db \
  -out peach_vs_arabidopsis.txt -evalue 1e-5 \
  -outfmt 6 -max_target_seqs 1 -num_threads 4

# 10. Circos plot
cat > circos.R << 'EOF'
library(circlize)
df <- read.table("chr_len.txt", header=F, sep="\t")
colnames(df) <- c("chr", "len")
gc <- read.table("GC.txt", header=F, sep="\t")
colnames(gc) <- c("chr", "pos", "gc")
pdf("circos.pdf", width=16, height=16)
circos.par(start.degree=90, clock.wise=TRUE, gap.degree=4)
circos.initialize(factors=as.character(df$chr), xlim=matrix(c(rep(0,nrow(df)), df$len), ncol=2))
circos.trackPlotRegion(factors=as.character(df$chr), ylim=c(0,10), track.height=0.07,
  panel.fun=function(x,y) { circos.text(CELL_META$xcenter, 8, CELL_META$sector.index, cex=1) })
circos.trackPlotRegion(factors=as.character(df$chr), ylim=c(0,100), track.height=0.05,
  panel.fun=function(x,y) {
    brk <- seq(0, df$len[df$chr==CELL_META$sector.index], by=5e6)
    brk <- brk[brk <= df$len[df$chr==CELL_META$sector.index]]
    labels <- ifelse(brk %% 1e7 == 0, paste0(brk/1e6, "Mb"), "")
    labels[1] <- "0Mb"
    if(length(brk)>0) circos.axis(major.at=brk, labels=labels, labels.cex=0.5)
  })
gc_min <- min(gc$gc); gc_max <- max(gc$gc)
circos.trackPlotRegion(factors=as.character(gc$chr), ylim=c(gc_min, gc_max), track.height=0.12,
  panel.fun=function(x,y) {
    d <- gc[gc$chr==CELL_META$sector.index,]
    if(nrow(d)>0) circos.lines(d$pos, d$gc, col="#cbc9e2", area=TRUE, border=NA, baseline=gc_min)
  })
dev.off()
EOF
Rscript circos.R

# 11. TE density correlation
cat > te corr.R << 'EOF'
library(ggplot2); library(hexbin)
te <- read.table("TE.txt", header=F, col.names=c("chr","pos","te"))
gene <- read.table("gene.txt", header=F, col.names=c("chr","pos","gene"))
d <- merge(gene, te, by=c("chr","pos"))
r <- cor(d$te, d$gene)
p <- ggplot(d, aes(x=te, y=gene)) + geom_hex(bins=50) +
  scale_fill_gradientn(colors=c("#FEF9E7","#FCF3CA","#E6F0FA","#AED6F1","#2E86C1")) +
  geom_smooth(method="lm", se=TRUE, color="black", fill="gray70", alpha=0.3) +
  annotate("text", x=75, y=280, label=sprintf("r = %.4f", r), size=4.5) +
  labs(x="TE Density (%)", y="Gene Count") + theme_bw()
ggsave("TE_corr.pdf", p, width=8, height=6)
EOF
Rscript te corr.R
