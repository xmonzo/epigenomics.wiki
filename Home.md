# EPIGENOMICS UVIC
###### Author: Xavier Monzonís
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

***

# 5. Distal regulatory activity
From section 4, we have obtained a set of ATAC-seq peaks in stomach and sigmoid_colon that lie outside gene coordinates. \
We will use these peaks as a starting point to build a catalogue of distal regulatory regions.

## Task 1 
Create a folder regulatory_elements inside epigenomics_uvic. This will be the folder where you store all your subsequent results.\
Folders in a similar way than previous analysis will be created:
```bash
cd ..
mkdir regulatory_elements
cd regulatory_elements
mkdir analyses
mkdir analyses/peaks.analysis
mkdir data
mkdir data/bigBed.files
mkdir data/bed.files
```

## Task 2
Distal regulatory regions are usually found to be flanked by both H3K27ac and H3K4me1. From your starting catalogue of open regions in each tissue, select those that overlap peaks of H3K27ac AND H3K4me1 in the corresponding tissue. \
You will get a list of candidate distal regulatory elements for each tissue. How many are they? \
\
We already downloaded a metadata file for the ChIP-seq analysis, ```metadata.tsv```. We will retrieve the data corresponding to H3K27ac and H3K4me1 from there.

### Download the bed files (H3K27ac and H3K4me1)
#### Retrieve IDs for H3K27ac
```bash
grep -F H3K27ac ../ChIP-seq/metadata.tsv |\
grep -F "bigBed_narrowPeak" |\
grep -F "pseudoreplicated_peaks" |\
grep -F "GRCh38" |\
awk 'BEGIN{FS=OFS="\t"}{print $1, $11, $23}' |\
sort -k2,2 -k1,1r |sort -k2,2 -u > analyses/bigBed.peaks.H3K27ac.ids.txt
```
#### Actually, download the files
```bash
cut -f1 analyses/bigBed.peaks.H3K27ac.ids.txt |\
while read filename; do
       wget -P data/bigBed.files "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed"
done
```

#### The same process with H3K4me1:
```bash
grep -F H3K4me1 ../ChIP-seq/metadata.tsv |\
grep -F "bigBed_narrowPeak" |\
grep -F "pseudoreplicated_peaks" |\
grep -F "GRCh38" |\
awk 'BEGIN{FS=OFS="\t"}{print $1, $11, $23}' |\
sort -k2,2 -k1,1r |sort -k2,2 -u > analyses/bigBed.peaks.H3K4me1.ids.txt
```
```bash
cut -f1 analyses/bigBed.peaks.H3K4me1.ids.txt |\
while read filename; do
       wget -P data/bigBed.files "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed"
done
```

### Check integrity of files 
#### MD5 hash of the original files (from metadata)
```bash
../bin/selectRows.sh <(cut -f1 analyses/bigBed.peaks.H3K27ac.ids.txt) ../ChIP-seq/metadata.tsv | cut -f1,46 > data/bigBed.files/md5sum.txt
../bin/selectRows.sh <(cut -f1 analyses/bigBed.peaks.H3K4me1.ids.txt) ../ChIP-seq/metadata.tsv | cut -f1,46 >> data/bigBed.files/md5sum.txt
```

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
The do not differ. Good!

### Convert bigBed to bed files
#### H3K27ac:
```bash
cut -f1 analyses/bigBed.peaks.H3K27ac.ids.txt |\
while read filename; do
      bigBedToBed data/bigBed.files/"$filename".bigBed data/bed.files/"$filename".bed
done
```
#### H3K4me1:
```bash
cut -f1 analyses/bigBed.peaks.H3K4me1.ids.txt |\
while read filename; do
      bigBedToBed data/bigBed.files/"$filename".bigBed data/bed.files/"$filename".bed
done
```

### BEDTOOLS
Append analyses/bigBed.peaks.H3K27ac.ids.txt analyses/bigBed.peaks.H3K4me1.ids.txt and create a new file
```bash
cat analyses/bigBed.peaks.H3K27ac.ids.txt analyses/bigBed.peaks.H3K4me1.ids.txt > analyses/combined.peaks.ids.txt
```
Identifiers:
```
# ENCFF872UHN	sigmoid_colon	H3K27ac-human
# ENCFF977LBD	stomach	H3K27ac-human
# ENCFF724ZOF	sigmoid_colon	H3K4me1-human
# ENCFF844XRN	stomach	H3K4me1-human
```
#### Sigmoid colon
First, intersect outside peaks and H3K4me1 mark
```bash
bedtools intersect -a ../ATAC-seq/analyses/peaks.analysis/peaks.outside.gene.sigmoid_colon.bed -b data/bed.files/ENCFF724ZOF.bed -u |\
  sort -u > analyses/peaks.analysis/H3K4me1.intersect.ouside.gene.ATAC.peaks.sigmoid_colon.bed
```
Second, intersect the output of the previous step with H3K27ac mark
```bash
bedtools intersect -a analyses/peaks.analysis/H3K4me1.intersect.ouside.gene.ATAC.peaks.sigmoid_colon.bed -b data/bed.files/ENCFF872UHN.bed -u |\
  sort -u > analyses/peaks.analysis/H3K4me1_H3K27ac.ouside.gene.ATAC.peaks.sigmoid_colon.bed
```

#### Stomach
First, intersect outside peaks and H3K4me1 mark
```bash
bedtools intersect -a ../ATAC-seq/analyses/peaks.analysis/peaks.outside.gene.stomach.bed -b data/bed.files/ENCFF844XRN.bed -u |\
  sort -u > analyses/peaks.analysis/H3K4me1.intersect.ouside.gene.ATAC.peaks.stomach.bed
```

Second, intersect the output of the previous step with H3K27ac mark
```bash
bedtools intersect -a analyses/peaks.analysis/H3K4me1.intersect.ouside.gene.ATAC.peaks.stomach.bed -b data/bed.files/ENCFF977LBD.bed -u |\
  sort -u > analyses/peaks.analysis/H3K4me1_H3K27ac.ouside.gene.ATAC.peaks.stomach.bed
```

List of candidate distal regulatory elements for each tissue.
```
wc -l analyses/peaks.analysis/H3K4me1_H3K27ac.ouside.gene.ATAC.peaks.stomach.bed
wc -l analyses/peaks.analysis/H3K4me1_H3K27ac.ouside.gene.ATAC.peaks*
# 14215 analyses/peaks.analysis/H3K4me1_H3K27ac.ouside.gene.ATAC.peaks.sigmoid_colon.bed
# 8022 analyses/peaks.analysis/H3K4me1_H3K27ac.ouside.gene.ATAC.peaks.stomach.bed
# 22237 total
```

## Task 3
Focus on regulatory elements that are located on chromosome 1 and generate a file ```regulatory.elements.starts.tsv``` that contains the name of the regulatory region (i.e. the name of the original ATAC-seq peak) and the start (5') coordinate of the region. \
\
Which columns store the right information?
```bash
head -1 analyses/peaks.analysis/H3K4me1_H3K27ac.ouside.gene.ATAC.peaks.stomach.bed | awk 'BEGIN{FS=OFS="\t"}{for (i=1;i<=NF;i++){print $i, i}}'
```
Columns 2 and 4

```bash
for tissue in sigmoid_colon stomach; do
	awk 'BEGIN{FS=OFS="\t"}$1=="chr1"{print $4, $2}' analyses/peaks.analysis/H3K4me1_H3K27ac.ouside.gene.ATAC.peaks."$tissue".bed > analyses/regulatory.elements.starts."$tissue".tsv
done
```
```
wc -l analyses/regulatory.elements.starts* 
# 1521 analyses/regulatory.elements.starts.sigmoid_colon.tsv
# 987 analyses/regulatory.elements.starts.stomach.tsv
# 2508 total
```

## Task 4
Focus on protein-coding genes located on chromosome 1. From the BED file of gene body coordinates that you generated here, prepare a tab-separated file called ```gene.starts.tsv``` which will store the name of the gene in the first column, and the start coordinate of the gene on the second column (REMEMBER: for genes located on the minus strand, the start coordinate will be at the 3'). 
```hint: awk 'BEGIN{FS=OFS="\t"}{if ($6=="+"){start=$2} else {start=$3}; print $4, start}'```

```bash
grep -w chr1 ../ATAC-seq/annotation/gencode.v24.protein.coding.gene.body.bed | awk 'BEGIN{FS=OFS="\t"}{if ($6=="+"){start=$2} else {start=$3}; print $4, start}' > analyses/gene.starts.tsv
```

## Task 5
Download or copy this python script inside the epigenomics_uvic/bin folder. Have a look at the help page of this script to understand how it works:
```
python ../bin/get.distance.py -hn
```

```bash
cd ../bin
```

Copy the script with a text editor
```
nano get.distance.py
```

Complete the python script so that for a given coordinate --start the script returns the closest gene, the start of the gene and the distance of the regulatory element. \
The completed python script ```get.distance.py``` is uploaded in this repository.

```bash
cd regulatory_elements
python ../bin/get.distance.py --input analyses/gene.starts.tsv --start 980000
# ENSG00000187642.9	982093	2093
```

## Task 6
For each regulatory element contained in the file ```regulatory.elements.starts.tsv```, retrieve the closest gene and the distance to the closest gene using the python script you created above.
```bash
for tissue in sigmoid_colon stomach; do
cat analyses/regulatory.elements.starts.$tissue.tsv | while read element start; do 
   python ../bin/get.distance.py --input analyses/gene.starts.tsv --start $start
done > regulatoryElements.genes.distances.$tissue.tsv
done
```

## Task 7
Use R to compute the mean and the median of the distances stored in ```regulatoryElements.genes.distances.tsv```.
```R
R
sigmoid_colon_dist <- read.delim("regulatoryElements.genes.distances.sigmoid_colon.tsv", header = FALSE)
mean(sigmoid_colon_dist[,3])
# 73635.89
median(sigmoid_colon_dist[,3])
# 35802

stomach_dist <- read.delim("regulatoryElements.genes.distances.stomach.tsv", header = FALSE)
mean(stomach_dist[,3]) 
# 45227.05
median(stomach_dist[,3]) 
# 27735
```

