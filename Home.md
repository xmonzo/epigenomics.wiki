# 4. EN‐TEx ATAC‐seq data: downstream analyses

First of all, run the docker image:

```bash
sudo docker run -v $PWD:$PWD -w $PWD --rm -it dgarrimar/epigenomics_course
```

Move to folder ATAC-seq, and create folders to store bigBed data files and peaks analyses files. \
Make sure the files are organized in a consistent way as done for ChIP-seq.

Use ```mkdir``` to organize the folders:
```bash
mkdir analyses
mkdir analyses/peaks.analysis
mkdir data/bigBed.files 
mkdir data/bigWig.files
mkdir data/bigBed.files
mkdir data bed.files
```

Retrieve from a newly generated metadata file ATAC-seq peaks (bigBed narrow, pseudoreplicated peaks, assembly GRCh38) for stomach and sigmoid_colon for the same donor used in the previous sections. 

##  Metadata retrieval
* Go to the ENCODE portal > data > Epigenomics from four individuals (ENTEx)
* Navigate to the selected donor (ENCDO451RUA)
* Select all experiments derived from the donor: Functional genomics experiments from this donor > View all
* Narrow down the search to the desired experiments (ATAC-seq on stomach and sigmoid colon): \
In the Experiment Search toolbar on the left select: _Assay title_: ATAC-seq and _Biosample term name_: stomach AND sigmoid colon\
This will give us two results --> Download > Download selected files. On top of the file, there is the url that will be used in the following step.

```bash
cd epigenomics_uvic/ATAC-seq
../bin/download.metadata.sh "https://www.encodeproject.org/metadata/?replicates.library.biosample.donor.uuid=d370683e-81e7-473f-8475-7716d027849b&status=released&status=submitted&status=in+progress&assay_title=ATAC-seq&biosample_ontology.term_name=stomach&biosample_ontology.term_name=sigmoid+colon&type=Experiment"

head -1 metadata.tsv | awk 'BEGIN{FS=OFS="\t"}{for (i=1;i<=NF;i++){print $i, i}}' # we want columns 1, 11 and 23
```

##  Download the files (peak calling and FC signal files)
### Retrieve IDs, create 'bigBed.peaks.ids.txt'
```bash
grep -F "bigBed_narrowPeak" metadata.tsv|\
grep -F "pseudoreplicated_peaks" |\
grep -F "GRCh38" |\
awk 'BEGIN{FS=OFS="\t"}{print $1, $11, $23}' |\
sort -k2,2 -k1,1r |\
sort -k2,2 -u > analyses/bigBed.peaks.ids.txt
```

```
# ENCFF287UHP	sigmoid_colon	
# ENCFF762IFP	stomach
```

###  Actually, download the files using the IDs
```bash
cut -f1 analyses/bigBed.peaks.ids.txt |\
while read filename; do
       wget -P data/bigBed.files "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed"
done
```

### Check integrity of the files
#### MD5 hash of the original files (from metadata)
../bin/selectRows.sh <(cut -f1 analyses/bigBed.peaks.ids.txt) metadata.tsv | cut -f1,46 > data/bigBed.files/md5sum.txt

#### compute MD5 hash on the downloaded files
```bash
 cat data/bigBed.files/md5sum.txt |\
  while read filename original_md5sum; do 
    md5sum data/bigBed.files/"$filename".bigBed |\
    awk -v filename="$filename" -v original_md5sum="$original_md5sum" 'BEGIN{FS=" "; OFS="\t"}{print filename, original_md5sum, $1}' 
  done > tmp 
  mv tmp data/bigBed.files/md5sum.txt
```

To make sure there are no files for which original and computed MD5 hashes differ:
```bash  
awk '$2!=$3' data/bigBed.files/md5sum.txt
```
We get no output so, everything should be fine!\
double check:
```
head data/bigBed.files/md5sum.txt 
#ENCFF287UHP	46f2ae76779da5be7de09b63d5c2ceb9	46f2ae76779da5be7de09b63d5c2ceb9
#ENCFF762IFP	f6a97407b6ba4697108e74451fb3eaf4	f6a97407b6ba4697108e74451fb3eaf4
```

##  For each tissue, run an intersection analysis using BEDTools
```bash
cd .. # (~/epigenomics_uvic#)
```

As we have prepared the annotation files for the ChIPseq analysis, we can copy them:
```bash
cp ChIP-seq/annotation/gencode.v24.protein.coding.non.redundant.TSS.bed ATAC-seq/annotation/ # for step 1)
cp ChIP-seq/annotation/gencode.v24.protein.coding.gene.body.bed ATAC-seq/annotation/ # for step 2)
```

### First, we need to transform the bigBed to bed files:
```bash
cut -f1 analyses/bigBed.peaks.ids.txt |\
while read filename; do
      bigBedToBed data/bigBed.files/"$filename".bigBed data/bed.files/"$filename".bed
done
```
```
#root@eaf20d950c4e:/Users/pome/epigenomics_uvic/ATAC-seq# ls data/bed.files/
#ENCFF287UHP.bed  ENCFF762IFP.bed
```

## BEDTOOLS
### 1) the number of peaks that intersect promoter regions
Loop through each tissue and count the number of peaks that intersect promoter regions
```bash
 cut -f-2 analyses/bigBed.peaks.ids.txt |\
while read filename tissue; do 
  bedtools intersect -a data/bed.files/"$filename".bed -b annotation/gencode.v24.protein.coding.non.redundant.TSS.bed -u |\
  sort -u > analyses/peaks.analysis/peaks.intersect.promoters."$tissue".txt
done
```
```
# root@eaf20d950c4e:~/epigenomics_uvic/ATAC-seq/analyses/peaks.analysis# wc -l peaks.intersect*.txt
  #47871 peaks.intersect.promoters.sigmoid_colon.txt
  #44749 peaks.intersect.promoters.stomach.txt
  #92620 total
```

### 2) the number of peaks that fall outside gene coordinates (whole gene body, not just the promoter regions)
```bash
cut -f-2 analyses/bigBed.peaks.ids.txt |\
while read filename tissue; do 
	bedtools intersect -a data/bed.files/"$filename".bed -b annotation/gencode.v24.protein.coding.gene.body.bed -v |\
	sort -u > analyses/peaks.analysis/peaks.outside.gene."$tissue".bed
done
```
```
wc -l analyses/peaks.analysis/peaks.out*.bed
#37035 analyses/peaks.analysis/peaks.outside.gene.sigmoid_colon.bed
#34537 analyses/peaks.analysis/peaks.outside.gene.stomach.bed
#71572 total
```

