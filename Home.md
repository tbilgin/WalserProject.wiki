# Welcome to the WalserProject wiki!

generate public samples files: columns 1-5, 14-

### all the info on the samples:
http://reichdata.hms.harvard.edu/pub/datasets/sgdp/

### download the tarball for the public samples
`wget 'https://sharehost.hms.harvard.edu/genetics/reich_lab/sgdp/vcf_variants/vcfs.variants.public_samples.279samples.tar'`

### extract european samples
`tar -xvf vcfs.variants.public_samples.279samples.tar LP6005442-DNA_E10.annotated.nh2.variants.vcf.gz`

### filter the vcf files (bcftools needed)
`cat ../public_sample_vcfs.list | while read l; do bcftools filter -e 'QUAL<20' -e 'FL = "N"' $l -o filtered_"$l" -O z; done`

### index the vcf files
`cat ../public_sample_vcfs.list | while read l; do bcftools index filtered_"$l" -t; done`

### merge all the vcf files 
`bcftools merge -m all filtered*.annotated.nh2.variants.vcf.gz -o merged_public_samples.vcf`

### remove the multiallelic records
`awk '!match($5, /\,/) {print}' merged_public_samples.vcf > merged_public_samples_monoallelic.vcf`

### generate the first version the endfile: columns to be used from this file: chrom, pos, id, ref, alt, sample genotypes
`bcftools query -f '%CHROM \t %POS \t %ID \t %REF \t %ALT \t GT:[ %GT] \t FL:[ %FL]\n' merged_public_samples_monoallelic.vcf > public_samples_cols_1-5_14.txt`

### generate a bed file with coordinates of interest
`egrep -v '#' merged_public_samples.vcf | awk '{print "chr"$1"\t"$2"\t"$2+1}' > public_samples_variant_coordinates.bed`

# generate ancestor column 6

### download the 1000 Genome ancestral files 
wget 'ftp://ftp.1000genomes.ebi.ac.uk/vol1/ftp/phase1/analysis_results/supporting/ancestral_alignments//human_ancestor_GRCh37_e59.tar.bz2'

`tar -xvjf human_ancestor_GRCh37_e59.tar.bz2`

### generate the human ancestral fasta file (change chr titles before)
`ls human_ancestor_GRCh37_e59/*.fa | sort -V | while read file; do cat $file; done > human_ancestor_1000G.fa`

### get the alleles for the given coordinates
`bedtools getfasta -fi human_ancestor_1000G.fa -bed public_samples_variant_coordinates.bed -tab -fo ancestor_alleles.fa`

### for me to do a sanity check, run both:
`head -200 test3.fa | egrep -v '>' | tr -d '\n' `

`egrep -v '#' merged_public_samples.vcf | awk '{print }' | head -100| tr -d '\n'`

### generate the ancestor column of the file
`egrep -v '>' ancestor_alleles.fa`


# generate chimp column 7

### download chain file of panTro to hg19 
`wget 'ftp://hgdownload.soe.ucsc.edu/goldenPath//hg19/liftOver/hg19ToPanTro4.over.chain.gz'`

### use liftover tool (http://hgdownload.cse.ucsc.edu/admin/exe/linux.x86_64/liftOver) to find corresponding coordinates 
`./liftOver public_samples_variant_coordinates.bed hg19ToPanTro4.over.chain.gz human2chimp_lifted.bed human2chimp_unlifted.bed`

### download the chimp ref (panTro4?), unzip it
`wget 'http://hgdownload.soe.ucsc.edu/goldenPath/panTro4/bigZips/panTro4.fa.gz'`

### generate the aligned liftover file:
`grep -v -F -f human2chimp_unlifted.bed public_samples_variant_coordinates.bed > lifted_coordinates.bed`

### using the ref genome and bedtools get the alleles for the given coordinates
`bedtools getfasta -fi panTro4.fa -bed human2chimp_lifted.bed -fo chimp_alleles.fa`

`egrep -v '>' chimp_alleles.fa > chimp_alleles.txt`

`paste lifted_coordinates.bed chimp_alleles.txt > chimp_alleles_on_human.bed`

### generate the chimp column of the file: locate unlifted alleles first
`cat ../public_samples/public_samples_variant_coordinates.bed | while read l; do chimp=$(egrep "$l" chimp_alleles_on_human.bed | awk '{print $4}'); echo $l $chimp | tr ' ' '\t'; done > chimp_alleles.bed`


# generate annot column 8

### download the variant effect predictor tool, install 
`wget 'https://github.com/Ensembl/ensembl-tools/archive/release/87.zip'`

### generate vep files with most severe
`perl variant_effect_predictor.pl --input_file ../../../public_samples/merged_public_samples_monoallelic.vcf -o public_samples_vep_most_severe.txt --cache --port 3337 --stats_text --variant_class --most_severe`

### generate the annot column of the file


# generate gerp column 9

### download gerp scores
`wget 'http://mendel.stanford.edu/SidowLab/downloads/gerp/hg19.GERP_elements.tar.gz'`

`mkdir gerp_scores; tar -xvf hg19.GERP_elements.tar gerp_scores/`

### make them into bedfiles
`ls *elems.txt | sort -V | while read file; do name=$(echo $file | cut -d _ -f 2); cat $file | while read line; do echo $name $line | tr ' ' '\t'; done; done > ../gerp_scores.bed`

### download the gerp file
`wget 'ftp://hgdownload.soe.ucsc.edu/gbdb/hg19/bbi/All_hg19_RS.bw'`

### download the necessary tool
`wget 'http://hgdownload.cse.ucsc.edu/admin/exe/linux.x86_64/bigWigToWig'`

### add it to path
`if [ -d "$HOME/bin" ] ; then`
    `PATH="$HOME/bin:$PATH:/usr/local/bin/bcftools:/usr/local/bin/bigWigToWig"`
`fi`

`export PATH="$PATH:/usr/local/bin/bcftools:/usr/local/bin/bigWigToWig"`

### generate the scores:
`perl variant_effect_predictor.pl -cache --port 3337 -i merged_public_samples.vcf -o public_samples_gerp.txt -custom All_hg19_RS.bw,GERP,bigwig`

### use bedtools intersect to extract scores of the coordinates


# generate c score column 10

### download Cadd score data set for all SNVs for 1000G samples:
`wget 'http://krishna.gs.washington.edu/download/CADD/v1.3/whole_genome_SNVs.tsv.gz.tbi'`

### copy the script from the cadd website to a extractScoresVCF.py script, make it executable:

### generate the cadd scores for the given coordinates, dont forget to check if there are unknown scores:
`cat merged_public_samples.vcf | python extractScoresVCF.py -p storage/whole_genome_SNVs.tsv.gz | gzip -c > cadd_scores.tsv.gz`


# generate polyphen column 11

### which one of the polyphen do we want?

HumDiv: 5564 deleterious + 7539 neutral mutations from the same set of 978 
human proteins.

HumVar: 22196 deleterious + 21119 neutral mutations in 9679 human proteins, no 
restriction on deleterious and neutral mutations coming from same proteins.

HumDiv is Mendelian disease variants vs. divergence from close mammalian 
homologs of human proteins (>=95% sequence identity).

HumVar is all human variants associated with some disease (except cancer 
mutations) or loss of activity/function vs. common (minor allele frequency >1%)
human polymorphism with no reported association with a disease of other 
effect. 

### use vep to compute polyphen scores:
`perl variant_effect_predictor.pl --input_file ../../../merged_public_samples.vcf -o public_samples_vep_w_polyphen.txt --cache --port 3337 --stats_text --variant_class --polyphen b`

`perl variant_effect_predictor.pl --input_file ../../../merged_public_samples.vcf -o public_samples_vep_w_polyphen.txt --cache --port 3337 --stats_text --variant_class --humdiv`

### generate the column


# generate polyphen column 12-13

### download the data for each chromosome:
`wget 'http://hgdownload.cse.ucsc.edu/goldenPath/hg19/phyloP46way/vertebrate/chr1.phyloP46way.wigFix.gz'`

### download the tool to generate a convert wig to bigwig file:
`wget 'http://hgdownload.cse.ucsc.edu/admin/exe/linux.x86_64/wigToBigWig'`

### get chromosome sizes
`wget 'ftp://hgdownload.soe.ucsc.edu/goldenPath//hg19/bigZips/hg19.chrom.sizes'`

### generate bigwig files
`./wigToBigWig chr1.phyloP46way.wigFix hg19.chrom.sizes chr1.phyloP46way.bw`

### generate the scores for phylop46
`perl variant_effect_predictor.pl -cache --port 3337 -i ../../../merged_public_samples.vcf -o public_samples_phylop46.txt -custom chr1.phyloP46way.bw,phylop46,bigwig`

### convert to bedfile (use either the ucsc tool or bedops)
??