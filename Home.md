# Welcome to the WalserProject wiki!

# generate public samples files: CHROM, POS, ID, REF, ALT, Genotypes, Derived Alleles

### all the info on the samples:
http://reichdata.hms.harvard.edu/pub/datasets/sgdp/

### download the tarball for the public samples
`wget 'https://sharehost.hms.harvard.edu/genetics/reich_lab/sgdp/vcf_variants/vcfs.variants.public_samples.279samples.tar'`

### extract european samples
`tar -xvf vcfs.variants.public_samples.279samples.tar LP6005442-DNA_E10.annotated.nh2.variants.vcf.gz`

### filter the vcf files (bcftools needed)
`cat ../public_sample_vcfs.list | while read l; do bcftools filter -e 'QUAL<20 || FL = "N" || FL = "0" || FL = "1" || FL = "2" || FL = "3" || FL = "4" || FL = "5" || FL = "6" || FL = "7" || FL = "8"' $l -o filtered_"$l" -O z; done`

### index the vcf files
`cat ../public_sample_vcfs.list | while read l; do bcftools index filtered_"$l" -t; done`

### merge all the vcf files 
`bcftools merge -m all filtered*.annotated.nh2.variants.vcf.gz -o merged_public_samples.vcf`

### remove the multiallelic records
`awk '!match($5, /\,/) {print}' merged_public_samples.vcf > public_samples_biallelic.vcf`

### generate the first version the endfile: columns to be used from this file: chrom, pos, id, ref, alt, sample genotypes
`bcftools query -f '%CHROM \t %POS \t %ID \t %REF \t %ALT \t GT:[ %GT] \t FL:[ %FL]\n' public_samples_biallelic.vcf > public_samples_cols_1-5_14.txt`

### generate a bed file with coordinates of interest
`egrep -v '#' merged_public_samples_biallelic.vcf | awk '{print "chr"$1"\t"$2"\t"$2+1}' > public_samples_variant_coordinates.bed`

# generate the column AA1000G

### download the 1000 Genome ancestral files 
`wget 'ftp://ftp.1000genomes.ebi.ac.uk/vol1/ftp/phase1/analysis_results/supporting/ancestral_alignments//human_ancestor_GRCh37_e59.tar.bz2'`

`tar -xvjf human_ancestor_GRCh37_e59.tar.bz2`

### generate the human ancestral fasta file (change chr titles before)
`ls human_ancestor_GRCh37_e59/*.fa | sort -V | while read file; do cat $file; done > human_ancestor_1000G.fa`

### get the alleles for the given coordinates
`bedtools getfasta -fi human_ancestor_1000G.fa -bed public_samples_variant_coordinates.bed -tab -fo AA1000G.fa`

### for me to do a sanity check, run both:
`head -200 AA1000G.fa | awk '{print $2}' `

`egrep -v '#' merged_public_samples.vcf | awk '{print $4}' | head -100| tr -d '\n'`

### generate the ancestor column of the file



# generate the column CHIMP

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


# generate the column ANNOT

### download the variant effect predictor tool, install 
`wget 'https://github.com/Ensembl/ensembl-tools/archive/release/87.zip'`

### generate vep files with most severe
`perl variant_effect_predictor.pl -i ../../../public_samples/public_samples_biallelic.vcf -o public_samples_vep_most_severe.txt --cache --port 3337 --stats_text --variant_class --most_severe`

### generate the annot column of the file


# generate the column GERP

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
`perl variant_effect_predictor.pl -cache --port 3337 -i public_samples/public_samples_biallelic.vcf -o public_samples_gerp.txt -custom All_hg19_RS.bw,GERP,bigwig`

### use bedtools intersect to extract scores of the coordinates


# generate the column C score

### download Cadd score data set for all SNVs for 1000G samples:
`wget 'http://krishna.gs.washington.edu/download/CADD/v1.3/whole_genome_SNVs.tsv.gz.tbi'`

### copy the script from the cadd website to a extractScoresVCF.py script, make it executable:

### generate the cadd scores for the given coordinates, dont forget to check if there are unknown scores:
`cat public_samples_biallelic.vcf | python extractScoresVCF.py -p storage/whole_genome_SNVs.tsv.gz | gzip -c > cadd_scores.tsv.gz`


# generate the column PolyPhen

### use vep to compute polyphen scores:
`perl variant_effect_predictor.pl -i ../../../public_samples/public_samples_biallelic.vcf -o public_samples_vep_w_polyphen.txt --cache --port 3337 --stats_text --variant_class --polyphen b`

### generate the column


# generate the column PhyloP46

### download the data for each chromosome:
`wget 'http://hgdownload.cse.ucsc.edu/goldenPath/hg19/phyloP46way/vertebrate/chr1.phyloP46way.wigFix.gz'`

### download the tool to generate a convert wig to bigwig file:
`wget 'http://hgdownload.cse.ucsc.edu/admin/exe/linux.x86_64/wigToBigWig'`

### get chromosome sizes
`wget 'ftp://hgdownload.soe.ucsc.edu/goldenPath//hg19/bigZips/hg19.chrom.sizes'`

### generate bigwig files
`./wigToBigWig chr1.phyloP46way.wigFix hg19.chrom.sizes chr1.phyloP46way.bw`

### generate the scores for phylop46
`perl variant_effect_predictor.pl -cache --port 3337 -i ../../../public_samples_biallelic.vcf -o public_samples_phylop46.txt -custom chr1.phyloP46way.bw,phylop46,bigwig`

### convert to bedfile (use either the ucsc tool or bedops)
??

# generate the column PhyloP100

### download the data for each chromosome:
`wget 'http://hgdownload.cse.ucsc.edu/goldenPath/hg19/phyloP46way/vertebrate/chr1.phyloP46way.wigFix.gz'`

### download the tool to generate a convert wig to bigwig file:
`wget 'http://hgdownload.cse.ucsc.edu/admin/exe/linux.x86_64/wigToBigWig'`

### get chromosome sizes
`wget 'ftp://hgdownload.soe.ucsc.edu/goldenPath//hg19/bigZips/hg19.chrom.sizes'`

### generate bigwig files
`./wigToBigWig chr1.phyloP46way.wigFix hg19.chrom.sizes chr1.phyloP46way.bw`

### generate the scores for phylop46
`perl variant_effect_predictor.pl -cache --port 3337 -i ../../../public_samples_biallelic.vcf -o public_samples_phylop46.txt -custom chr1.phyloP46way.bw,phylop46,bigwig`



### generate the end file: there are still some issues to fix on the format of the output. Also I will comment on each line soon.
head -100 small_set_of_coordinates.txt | 

	while read l; 

			do  chr=$(echo $l | awk '{print $1}'); 

				pos=$(echo $l | awk '{print $2}'); 

				chrn=$(echo $chr | tr -d 'chr'); 

				snp_id=$(awk -v "chrn=$chrn" -v "pos=$pos" '{if ($1==chrn && $2==pos) print $3}' public_samples_FL9.vcf);

				ref=$(awk -v "chrn=$chrn" -v "pos=$pos" '{if ($1==chrn && $2==pos) print $4}' public_samples_FL9.vcf);

				alt=$(awk -v "chrn=$chrn" -v "pos=$pos" '{if ($1==chrn && $2==pos) print $5}' public_samples_FL9.vcf);

				AA=$(egrep -e $chr':'$pos'-' ../AA1000G_files/AA1000G.fa | cut -f 2);

				chimp=$(awk -v "chr=$chr" -v "pos=$pos" '{if ($1==chr && $2==pos) print $4}' ../chimp_files/chimp_alleles_on_human.bed);

				vep=$(grep $chrn:$pos ../ensembl-tools-release-87/scripts/variant_effect_predictor/public_samples_vep_most_severe.txt | cut -f 7 | sort | uniq | tr '\n' ';'); 

				gerp=$(grep $chrn:$pos ../ensembl-tools-release-87/scripts/variant_effect_predictor/public_samples_gerp.txt | cut -d ';' -f 2 | grep GERP | sort | uniq | sed -e 's/GERP=//g' | tr '\n' ';'); 

				cadd=$(echo $l | awk -v "chrn=$chrn" -v "pos=$pos" '{if ($1==chrn && $2==pos) print $6}' ../cadd_scores.tsv);

				polyphen=$(grep $chrn:$pos ../ensembl-tools-release-87/scripts/variant_effect_predictor/public_samples_vep_w_polyphen.txt | grep -o '('0.*')' | tr -d ')' | tr -d '(' | head | sort | uniq | tr '\n' ';'); 

				phylop46=$(grep $chrn:$pos ../ensembl-tools-release-87/scripts/variant_effect_predictor/public_samples_phylop46.txt | grep -o 'phylop46=*.*;' | cut -d '=' -f 2 | cut -d ';' -f 1 | sort | uniq | tr '\n' ';');

				phylop100=$(grep $chrn:$pos ../ensembl-tools-release-87/scripts/variant_effect_predictor/public_samples_phylop100.txt | grep -o 'phylop100=*.*;' | cut -d '=' -f 2 | cut -d ';' -f 1 | sort | uniq | tr '\n' ';');

				gt=$(awk -v "chrn=$chrn" -v "pos=$pos" '{if ($1==chrn && $2==pos) print}' public_samples_cols_1-5_14.txt | cut -d ' ' -f 12-86 | tr ' ' '\n' | tr '/' '\t' | tr '.' '3' | awk '{print $1+$2}' | tr '6' '.' | tr '\n' ';');

				gt_AA=$(awk -v "chrn=$chrn" -v "pos=$pos" '{if ($1==chrn && $2==pos) print}' public_samples_cols_1-5_14.txt | cut -d ' ' -f 12-86 | sed -e "s/0/$ref/g" | sed -e "s/1/$alt/g" | sed -e "s/$AA/0/gI" | sed -e "s/[A-Z]/1/g" | tr ' ' '\n' | tr '/' '\t' | tr '.' '3' | awk '{print $1+$2}' | tr '6' '.' | tr '\n' ';');

				gt_chimp=$(awk -v "chrn=$chrn" -v "pos=$pos" '{if ($1==chrn && $2==pos) print}' public_samples_cols_1-5_14.txt | cut -d ' ' -f 12-86 | sed -e "s/0/$ref/g" | sed -e "s/1/$alt/g" | sed -e "s/$chimp/0/gI" | sed -e "s/[A-Z]/1/g" | tr ' ' '\n' | tr '/' '\t' | tr '.' '3' | awk '{print $1+$2}' | tr '6' '.' | tr '\n' ';');

				gt_both=$(awk -v "chrn=$chrn" -v "pos=$pos" '{if ($1==chrn && $2==pos) print}' public_samples_cols_1-5_14.txt | cut -d ' ' -f 12-86 | sed -e "s/0/$ref/g" | sed -e "s/1/$alt/g" | sed -e "s/$chimp/0/gI" | sed -e "s/$AA/0/gI" | sed -e "s/[A-Z]/1/g" | tr ' ' '\n' | tr '/' '\t' | tr '.' '3' | awk '{print $1+$2}' | tr '6' '.' | tr '\n' ';');

				FT=$(awk -v "chrn=$chrn" -v "pos=$pos" '{if ($1==chrn && $2==pos) print}' public_samples_cols_1-5_14.txt | cut -d ' ' -f 89-163);

				
		echo -e $chr"\t"$pos"\t"$snp_id"\t"$ref"\t"$alt"\t"$AA"\t"$chimp"\t"$vep"\t"$gerp"\t"$cadd"\t"$polyphen"\t"$phylop46"\t"$pyhlop100"\t"$gt"\t"$gt_AA"\t"$gt_chimp"\t"$gt_both;done > end_file.txt

               done