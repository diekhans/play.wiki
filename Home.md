# Set up the environment 

We start running the following docker container:

```
sudo docker run -v /Users/scarbonell/Desktop/Epigenomics:/Users/scarbonell/Desktop/Epigenomics -w /Users/scarbonell/Desktop/Epigenomics --rm -it dgarrimar/epigenomics_course
```
And we prepare directories to store the results of the analyses using the same structure we used for ChIP-seq analysis. For more details see [here](https://github.com/bborsari/epigenomics_uvic/wiki/3.1.-EN%E2%80%90TEx-ChIP%E2%80%90seq-data:-how-to-navigate-the-portal-and-run-the-chipnf-pipeline#12-prepare-directories-to-store-the-results-of-your-analyses).

# Background and objectives:

**ATAC-Seq**, **A**ssay for **T**ransposase-**A**ccessible **C**hromatin with sequencing, is a popular method for determining chromatin accessibility across the genome. The ATAC-Seq allows us to sequence regions of open chromatin, elucidating how chromatin packaging and other factors may affect gene expression. The method can help identify promoter regions and potential enhancers and silencers. 

The goal of this practice is to identify regulatory regions using ATAC-Seq data. The task is divided into 2 sections:

1. **EN‐TEx ATAC‐seq data analysis:** 

In this section, we will use 2 different tissues (stomach and sigmoid_colon) from EN-TEx donor 2 ATAC-seq data from ENCODE portal to obtain a set of ATAC-seq peaks in these 2 tissues that lie outside gene coordinates.
 
2. **Distal regulatory activity:** 

Next, we will use the ATAC-seq peaks obtained in the previous section to build a catalogue of distal regulatory regions.

# EN‐TEx ATAC‐seq data: downstream analyses

In this section, we will generate the ATAC-seq peaks which correspond to regions of open chromatin, which will allow us to identify regulatory regions. 

Move to ATAC-seq working directory

```
cd ATAC-seq
```

Download ENCODE ATAC-seq metadata from EN-TEx donor 2. To obtain the ATAC-seq ENCODE data we need to generate ATAC-seq peaks we'll follow the same procedure described in [How to navigate the ENCODE portal](https://github.com/bborsari/epigenomics_uvic/wiki/3.1.-EN%E2%80%90TEx-ChIP%E2%80%90seq-data:-how-to-navigate-the-portal-and-run-the-chipnf-pipeline#21-how-to-navigate-the-encode-portal). And finally we run:

```
../bin/download.metadata.sh "https://www.encodeproject.org/metadata/?replicates.library.biosample.donor.uuid=d370683e-81e7-473f-8475-7716d027849b&status=released&status=submitted&status=in+progress&assay_slims=DNA+accessibility&assay_title=ATAC-seq&biosample_ontology.term_name=sigmoid+colon&biosample_ontology.term_name=stomach&type=Experiment"
```

Explore the structure of the metadata file by having a look at the header and with awk find the field we are interested in

```
head -1 metadata.tsv

head -1 metadata.tsv | awk 'BEGIN{FS=OFS="\t"}{for (i=1;i<=NF;i++){print $i, i}}'
```

Inside epigenomics_uvic/ATAC-seq create the folders analyses data/bigBed.files to store the data

```
mkdir analyses

mkdir -p data/bigBed.files        #with -p we create the root folder if not present
```

Parse the metadata.tsv file to retrieve bigBed ATAC-seq data: 

```
grep -F ATAC-seq metadata.tsv |\
grep -F "bigBed_narrowPeak" |\
grep -F "pseudoreplicated_peaks" |\
grep -F "GRCh38" | \
awk 'BEGIN{FS=OFS="\t"}{print , 1, 3}' |        #With awk we select columns: File_accession, Biosample_term_name and Experiment_target\
sort -k2,2 -k1,1r |\
sort -k2,2 -u > analyses/bigBed.peaks.ids.txt 
```

with:

```
cat analyses/bigBed.peaks.ids.txt
```

we will get ATAC-seq bigBed ID for sigmoid_colon (ENCFF287UHP) and  stomach (ENCFF762IFP)

With the ID we can download them from ENCODE portal by doing: 

```
cut -f1 analyses/bigBed.peaks.ids.txt |\
while read filename; do
  wget -P data/bigBed.files "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed"; \ 
done
```

Check their integrity by verifying their MD5 hash (digital fingerprint of the file)

```
head -1 metadata.tsv | awk 'BEGIN{FS=OFS="\t"}{for (i=1;i<=NF;i++){print $i, i}}' ### MD5 is column 46
```

Check MD5 by doing:

```
for file_type in bigBed; do

  # retrieve original MD5 hash from the metadata
  ../bin/selectRows.sh <(cut -f1 analyses/"$file_type".*.ids.txt) metadata.tsv | cut -f1,46 > data/"$file_type".files/md5sum.txt

  # compute MD5 hash on the downloaded files
  cat data/"$file_type".files/md5sum.txt |\
  while read filename original_md5sum; do
    md5sum data/"$file_type".files/"$filename"."$file_type" |\
    awk -v filename="$filename" -v original_md5sum="$original_md5sum" 'BEGIN{FS=" "; OFS="\t"}{print filename, original_md5sum, }' 
  done > tmp\ 
  mv tmp data/"$file_type".files/md5sum.txt

  # make sure there are no files for which original and computed MD5 hashes differ
  awk '!=' data/"$file_type".files/md5sum.txt

done
```

We can double-check the files to be sure are correct moving to the bigBed directory and doing

```
cat md5sum.txt
```

And we will obtain:

<img width="1274" alt="ATAC_md5sum" src="https://user-images.githubusercontent.com/75372182/230788885-faa4d28c-a32b-4b5c-b721-dfd963750c3a.png">


### Annotation:

Now we need the annotation files, which will need to be the same GENCODE annotation version used by ENCODE to analyse the data.

```
mkdir annotation
```

Annotation files needed (GENCODE annotation v24): 
* gencode.v24.protein.coding.non.redundant.TSS.bed (list of promoters, [-2 kb, +2 Kb] from TSS, of protein-coding genes) 
* gencode.v24.protein.coding.gene.body.bed 

Instead of downloading them again as we did [here](https://github.com/bborsari/epigenomics_uvic/wiki/3.2.-EN%E2%80%90TEx-ChIP%E2%80%90seq-data:-downstream-analyses#21-which-gencode-version-do-i-need) we can make a copy from ChIP-seq/annotation and move to the folder ATAC-seq/annotation

```
cp /Users/scarbonell/Desktop/Epigenomics/epigenomics_uvic/ChIP-seq/annotation/{gencode.v24.protein.coding.non.redundant.TSS.bed,gencode.v24.protein.coding.gene.body.bed} /Users/scarbonell/Desktop/Epigenomics/epigenomics_uvic/ATAC-seq/annotation
```

Convert bigBed files of ATAC-seq peaks to BED files with the bigBedToBed command

```
mkdir data/bed.files
```
And then using `bigBedToBed`:

```
cut -f1 analyses/bigBed.peaks.ids.txt |\
while read filename; do
  bigBedToBed data/bigBed.files/"$filename".bigBed data/bed.files/"$filename".bed
done
```

Now we have the files we can start addressing task questions:

## 1. Report the number of peaks that intersect promoter regions

Retrieve peaks of ATAC-seq at the promoter region in each tissue:

```
mkdir analyses/peaks.analysis
```

```
cut -f-2 analyses/bigBed.peaks.ids.txt |\
while read filename tissue; do 
  bedtools intersect -a data/bed.files/"$filename".bed -b annotation/gencode.v24.protein.coding.non.redundant.TSS.bed -u > analyses/peaks.analysis/promoters.with.peaks."$tissue".ATACseq.bed\
done
```

Output files are:

```
head analyses/peaks.analysis/promoters.with.peaks.*.ATACseq.bed
```

<img width="1365" alt="head_promoters_with_peaks" src="https://user-images.githubusercontent.com/75372182/230788830-2ab9c099-b44c-4487-97c1-d7a04d49c3a2.png">



Finally, to report the ATAC-seq peaks in the promoter regions we do:

```
wc -l analyses/peaks.analysis/promoters.with.peaks.*.ATACseq.bed
```

And we get:


<img width="1369" alt="promoters_with_peaks" src="https://user-images.githubusercontent.com/75372182/230788545-1c729d18-1e97-4af8-b2b8-78de3be65ebf.png">



Sumariszing we have: **47871** ATAC-seq peaks in the promoter regions for **Sigmoid Colon** and **44749** for **Stomach** sample.

## 2. the number of peaks that fall outside gene coordinates (whole gene body, not just the promoter regions).

Combine the 2 bed files:

```
cat annotation/gencode.v24.protein.coding.gene.body.bed annotation/gencode.v24.protein.coding.non.redundant.TSS.bed > gencode.v24.genes-promoters.bed
```

```
cut -f-2 analyses/bigBed.peaks.ids.txt |\
   while read filename tissue; do
     bedtools intersect -a data/bed.files/"$filename".bed -b annotation/gencode.v24.genes-promoters.bed -v > analyses/peaks.analysis/peaks.outside.genes."$tissue".ATACseq.bed\
done
```

Explore the files and count the number of peaks for each tissue 

```
head analyses/peaks.analysis/peaks.outside.genes.*.ATACseq.bed
```
And to get the number of peaks outside genes:

```
wc -l analyses/peaks.analysis/peaks.outside.genes.*.ATACseq.bed
```
And we get:

<img width="1370" alt="peaks_outside_genes" src="https://user-images.githubusercontent.com/75372182/230789082-5778b0b0-b769-4a01-a877-82fc97a46319.png">



Sumariszing we have: **35306** ATAC-seq peaks outside genes for **Sigmoid Colon** and **32795** for **Stomach** sample.

