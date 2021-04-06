# Working enviroment
Docker loading
```
sudo docker run -v $PWD:$PWD -w $PWD --rm -it dgarrimar/epigenomics_course
```
Directory selection
```
cd epigenomics_uvic/ATAC-seq 
```
# EN‐TEx ATAC‐seq data: downstream analyses

Move to folder ATAC-seq, and create folders to store bigBed data files and peaks analyses files. Make sure the files are organized in a consistent way as done for ChIP-seq.

Create the bigBed files folder:
```
mkdir data
mkdir data/bigBed.files
mkdir data/bed.files
mkdir data/bigWig.files
```
Create the peaks analyses files folder:
```
mkdir analyses
mkdir analyses/peaks.analysis
```

## Retrieve from a newly generated metadata file ATAC-seq peaks (bigBed narrow, pseudoreplicated peaks, assembly GRCh38) for stomach and sigmoid_colon for the same donor used in the previous sections. Hint: have a look at what we did here. Make sure your md5sum values coincide with the ones provided by ENCODE.

```
# Download metadata file using download.metadata.sh
../bin/download.metadata.sh "https://www.encodeproject.org/metadata/?type=Experiment&replicates.library.biosample.donor.uuid=d370683e-81e7-473f-8475-7716d027849b&status=released&assay_title=ATAC-seq&biosample_ontology.term_name=sigmoid+colon&biosample_ontology.term_name=stomach%E2%80%9D"


# Retrive Column names
head -1 metadata.tsv | awk 'BEGIN{FS=OFS="\t"}{for (i=1;i<=NF;i++){print $i, i}}'

## Select the Ids of the peaks of interest
grep -F "bigBed_narrowPeak" metadata.tsv |\
grep -F "pseudoreplicated_peaks" |\
grep -F "GRCh38" |\
awk 'BEGIN{FS=OFS="\t"}{print $1, $10, $22}' |\
sort -k2,2 -k1,1r |\
sort -k2,2 -u > analyses/bigBed.peaks.ids.txt

## Download the Bigbed files
cut -f1 analyses/bigBed.peaks.ids.txt |\
while read filename; do
  wget -P data/bigBed.files "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed"
done

# Check the integrity of the downloaded files:
for file_type in bigBed ; do

  # retrieve original MD5 hash from the metadata
  ../bin/selectRows.sh <(cut -f1 analyses/"$file_type".*.ids.txt) metadata.tsv | cut -f1,45 > data/"$file_type".files/md5sum.txt

  # compute MD5 hash on the downloaded files 
  cat data/"$file_type".files/md5sum.txt |\
  while read filename original_md5sum; do 
    md5sum data/"$file_type".files/"$filename"."$file_type" |\
    awk -v filename="$filename" -v original_md5sum="$original_md5sum" 'BEGIN{FS=" "; OFS="\t"}{print filename, original_md5sum, $1}' 
  done > tmp 
  mv tmp data/"$file_type".files/md5sum.txt

  # make sure there are no files for which original and computed MD5 hashes differ
  awk '$2!=$3' data/"$file_type".files/md5sum.txt

done

## Convert bigBed files to Bed files
cut -f1 analyses/bigBed.peaks.ids.txt |\
while read filename; do
  bigBedToBed data/bigBed.files/"$filename".bigBed data/bed.files/"$filename".bed
done
```

## For each tissue, run an intersection analysis using BEDTools: report 1) the number of peaks that intersect promoter regions, 2) the number of peaks that fall outside gene coordinates (whole gene body, not just the promoter regions). Hint: have a look at what we did here and here.

1) Number of peaks that intersect promoter regions

```
# Create the annotation directory
mkdir annotation

# Copy the annotation form the CHIP-seq analysis

cp /home/me/epigenomics_uvic/ChIP-seq/annotation/gencode.v24.protein.coding.non.redundant.TSS.bed /home/me/epigenomics_uvic/ATAC-seq/annotation/gencode.v24.protein.coding.non.redundant.TSS.bed

# Select the peaks that intersect promoter regions for each tissue

cut -f-2 analyses/bigBed.peaks.ids.txt |\
while read filename tissue; do 
  bedtools intersect -a annotation/gencode.v24.protein.coding.non.redundant.TSS.bed -b data/bed.files/"$filename".bed -u |\
  cut -f7 |\
  sort -u > analyses/peaks.analysis/genes.with.peaks."$tissue".ATAC-seq.txt
done

cat analyses/bigBed.peaks.ids.txt |\
while read filename tissue; do 
  bedtools intersect -a data/bed.files/"$filename".bed -b annotation/gencode.v24.protein.coding.non.redundant.TSS.bed -v |\
  cut -f7 |\
  sort -u > analyses/peaks.analysis/genes.with.peaks."$tissue".ATAC-seq.txt 
done

# Check the number of peaks selected for sigmoid colon

wc -l analyses/peaks.analysis/genes.with.peaks.sigmoid_colon.ATAC-seq.txt 

# Check the number of peaks selected for stomach

wc -l analyses/peaks.analysis/genes.with.peaks.stomach.ATAC-seq.txt 
```
By doing so we get 38071 peaks for the sigmoid colon and 33169 for the stomach intersecting promoter regions.

2) Number of peaks that fall outside gene coordinates
```
cp /home/me/epigenomics_uvic/ChIP-seq/annotation/gencode.v24.protein.coding.gene.body.bed /home/me/epigenomics_uvic/ATAC-seq/annotation/gencode.v24.protein.coding.gene.body.bed

cat analyses/bigBed.peaks.ids.txt |\
while read filename tissue; do 
  bedtools intersect -a data/bed.files/"$filename".bed -b annotation/gencode.v24.protein.coding.non.redundant.TSS.bed -v |\
  cut -f7 |\
  sort -u > analyses/peaks.analysis/peaks.outside.genes."$tissue".ATAC-seq.txt 
done


wc -l analyses/peaks.analysis/peaks.outside.genes.sigmoid_colon.ATAC-seq.txt 


wc -l analyses/peaks.analysis/peaks.outside.genes.stomach.ATAC-seq.txt
```
Doing this process we get 24417 peaks for sigmoid colon and 21149 for stomach outside of gene cordinates.

# Distal regulatory activity

From section 4., you should have obtained a set of ATAC-seq peaks in stomach and sigmoid_colon that lie outside gene coordinates.

We will use these peaks as a starting point to build a catalogue of distal regulatory regions.

## Task 1: Create a folder regulatory_elements inside epigenomics_uvic. This will be the folder where you store all your subsequent results.

```
cd..
mkdir regulatory_elements
mkdir regulatory_elements/analyses
mkdir regulatory_elements/analyses/peaks.analysis
mkdir regulatory_elements/data
mkdir regulatory_elements/data/bed.files
mkdir regulatory_elements/data/bigBed.files
mkdir regulatory_elements/annotation

```

## Task 2: Distal regulatory regions are usually found to be flanked by both H3K27ac and H3K4me1. From your starting catalogue of open regions in each tissue, select those that overlap peaks of H3K27ac AND H3K4me1 in the corresponding tissue. You will get a list of candidate distal regulatory elements for each tissue. How many are they?

```
cd regulatory_elements
# Downloading bigBed files of H3K4me1
grep -F H3K4me1 /home/me/epigenomics_uvic/ChIP-seq/metadata.tsv |\
grep -F "bigBed_narrowPeak" |\
grep -F "pseudoreplicated_peaks" |\
grep -F "GRCh38" |\
awk 'BEGIN{FS=OFS="\t"}{print $1, $10, $22}' |\
sort -k2,2 -k1,1r |\
sort -k2,2 -u > analyses/bigBed.peaks.H3K4me1.txt

cut -f1 analyses/bigBed.peaks.H3K4me1.txt |\
while read filename; do
  wget -P data/bigBed.files "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed"
done


# Downloading bigBed files of H3K27ac
grep -F H3K27ac /home/me/epigenomics_uvic/ChIP-seq/metadata.tsv |\
grep -F "bigBed_narrowPeak" |\
grep -F "pseudoreplicated_peaks" |\
grep -F "GRCh38" |\
awk 'BEGIN{FS=OFS="\t"}{print $1, $10, $22}' |\
sort -k2,2 -k1,1r |\
sort -k2,2 -u > analyses/bigBed.peaks.H3K27ac.txt

cut -f1 analyses/bigBed.peaks.H3K27ac.txt |\
while read filename; do
  wget -P data/bigBed.files "https://www.encodeproject.org/files/$filename/@@download/$filename.bigBed"
done


# Check the integrity of the downloaded files:
for file_type in bigBed ; do

  # retrieve original MD5 hash from the metadata
  ../bin/selectRows.sh <(cut -f1 analyses/"$file_type".*.ids.txt) /home/me/epigenomics_uvic/ChIP-seq/metadata.tsv | cut -f1,45 > data/"$file_type".files/md5sum.txt

  # compute MD5 hash on the downloaded files 
  cat data/"$file_type".files/md5sum.txt |\
  while read filename original_md5sum; do 
    md5sum data/"$file_type".files/"$filename"."$file_type" |\
    awk -v filename="$filename" -v original_md5sum="$original_md5sum" 'BEGIN{FS=" "; OFS="\t"}{print filename, original_md5sum, $1}' 
  done > tmp 
  mv tmp data/"$file_type".files/md5sum.txt

  # make sure there are no files for which original and computed MD5 hashes differ
  awk '$2!=$3' data/"$file_type".files/md5sum.txt

done


# Converting those files from bigBed to Bed files
cut -f1 analyses/bigBed.peaks.H3K27ac.txt |\
while read filename; do
  bigBedToBed data/bigBed.files/"$filename".bigBed data/bed.files/"$filename".bed
done

cut -f1 analyses/bigBed.peaks.H3K4me1.txt |\
while read filename; do
  bigBedToBed data/bigBed.files/"$filename".bigBed data/bed.files/"$filename".bed
done


#Get the coincident peaks n both bed files for sigmoid colon
bedtools intersect -a data/bed.files/ENCFF724ZOF.bed -b data/bed.files/ENCFF872UHN.bed -u |\
sort -u > analyses/peaks.analysis/coordinates.with.both.peaks.sigmoid_colon.txt

#select the peaks outside genes
bedtools intersect -a analyses/peaks.analysis/coordinates.with.both.peaks.sigmoid_colon.txt -b /home/me/epigenomics_uvic/ChIP-seq/annotation/gencode.v24.protein.coding.non.redundant.TSS.bed -v |\
sort -u > analyses/peaks.analysis/coordinates.with.both.peaks.sigmoid_colon.outside.genes.txt

#Count the peaks
wc -l analyses/peaks.analysis/coordinates.with.both.peaks.sigmoid_colon.outside.genes.txt

#Get the coincident peaks n both bed files for stomach
bedtools intersect -a data/bed.files/ENCFF844XRN.bed -b data/bed.files/ENCFF977LBD.bed -u |\
sort -u > analyses/peaks.analysis/coordinates.with.both.peaks.stomach.txt

#select the peaks outside genes
bedtools intersect -a analyses/peaks.analysis/coordinates.with.both.peaks.stomach.txt -b /home/me/epigenomics_uvic/ChIP-seq/annotation/gencode.v24.protein.coding.non.redundant.TSS.bed -v |\
sort -u > analyses/peaks.analysis/coordinates.with.both.peaks.stomach.outside.genes.txt

#Count the peaks
wc -l analyses/peaks.analysis/coordinates.with.both.peaks.stomach.outside.genes.txt 


```
31379 sigmoid colon peaks and 22416 for stomach

## Task 3: Focus on regulatory elements that are located on chromosome 1 (hint: to parse a file based on the value of a specific column, have a look at what we did here), and generate a file regulatory.elements.starts.tsv that contains the name of the regulatory region (i.e. the name of the original ATAC-seq peak) and the start (5') coordinate of the region.

```
grep -F "chr1" analyses/peaks.analysis/coordinates.with.both.peaks.sigmoid_colon.outside.genes.txt |\
awk 'BEGIN{FS=OFS="\t"}{print $4, $2}' > analyses/peaks.analysis/regulatory.elements.starts.sigmoid_colon.tsv


grep -F "chr1" analyses/peaks.analysis/coordinates.with.both.peaks.stomach.outside.genes.txt |\
awk 'BEGIN{FS=OFS="\t"}{print $4, $2}' > analyses/peaks.analysis/regulatory.elements.starts.stomach.tsv
```


## Task 4: Focus on protein-coding genes located on chromosome 1. From the BED file of gene body coordinates that you generated here, prepare a tab-separated file called gene.starts.tsv which will store the name of the gene in the first column, and the start coordinate of the gene on the second column (REMEMBER: for genes located on the minus strand, the start coordinate will be at the 3'). Use the command below as a starting point:

`awk 'BEGIN{FS=OFS="\t"}{if ($6=="+"){start=$2} else {start=$3}; print $4, start}'`

```
awk 'BEGIN{FS=OFS="\t"} $1=="chr1" {if ($6=="+"){start=$2} else {start=$3}; print $4, start}' ../ATAC-seq/annotation/gencode.v24.protein.coding.gene.body.bed > analyses/gene.starts.tsv

wc -l analyses/gene.starts.tsv
```
There are 2047 peaks in gene.starts.tsv

## Task 5: Download or copy this python script inside the epigenomics_uvic/bin folder. Have a look at the help page of this script to understand how it works:
```
# Copy the script in the bin directory
cp /home/me/Downloads/get.distance.py /home/bin

# Read the help of the script
python ../bin/get.distance.py -h

```
```
# To read the python script
cat ../bin/get.distance.py

#Python script

#!/usr/bin/env python


#************
# LIBRARIES *
#************

import sys
from optparse import OptionParser


#*****************
# OPTION PARSING *
#*****************

parser = OptionParser()
parser.add_option("-i", "--input", dest="input")
parser.add_option("-s", "--start", dest="start")
options, args = parser.parse_args()

open_input = open(options.input)
enhancer_start = int(options.start)


#********
# BEGIN *
#********

maximum=1000000 # set maximum distance to 1 Mb
selectedGene="" # initialize the gene as empty
selectedGeneStart=0 # initialize the start coordinate of the gene as empty

for line in open_input.readlines(): # for each line in the input file
	gene, pos = line.strip().split('\t') # split the line into two columns based on a tab 
	pos = int(pos) # define a variable called position that correspond to the integer of the start of the gene
	dif = abs(pos-enhancer_start) # compute the absolute value of the difference between position and enhancer_start

	if dif< maximum : # if this absolute value is lower than x
		maximum = dif # this value will now be your current x
		selectedGene = gene # save gene as selectedGene
		selectedGeneStart = pos # save position as selectedGeneStart

print "\t".join([selectedGene, str(selectedGeneStart), str(maximum)])


```

This script takes as input two distinct arguments: 1) --input corresponds to the file gene.starts.tsv (i.e. the file you generated in Task #4); 2) --start corresponds to the 5' coordinate of a regulatory element. Complete the python script so that for a given coordinate --start the script returns the closest gene, the start of the gene and the distance of the regulatory element.

To make sure your script is working fine, run the following command:

python ../bin/get.distance.py --input gene.starts.tsv --start 980000

You should be getting this result:

ENSG00000187642.9	982093 2093


```
# Running the command to ensure it works fine
python ../bin/get.distance.py --input analyses/gene.starts.tsv --start 980000

# Correct output
ENSG00000187642.9	982093	2093

```

## Task 6. For each regulatory element contained in the file regulatory.elements.starts.tsv, retrieve the closest gene and the distance to the closest gene using the python script you created above. Use the command below as a starting point:

```
cat regulatory.elements.starts.tsv | while read element start; do 
   python ../bin/get.distance.py ... # to be completed by you; 
done > regulatoryElements.genes.distances.tsv
```

```
cat analyses/peaks.analysis/regulatory.elements.starts.sigmoid_colon.tsv | while read element start; do
 python ../bin/get.distance.py --input analyses/gene.starts.tsv --start $start
done > analyses/peaks.analysis/regulatoryElements.genes.distances.sigmoid_colon.tsv

cat analyses/peaks.analysis/regulatory.elements.starts.stomach.tsv | while read element start; do
 python ../bin/get.distance.py --input analyses/gene.starts.tsv --start $start
done > analyses/peaks.analysis/regulatoryElements.genes.distances.stomach.tsv

```
## Task 7: Use R to compute the mean and the median of the distances stored in regulatoryElements.genes.distances.tsv.

```
#Save distances
cut -f3 analyses/peaks.analysis/regulatoryElements.sigmoid_colon.genes.distances.tsv > analyses/peaks.analysis/regulatoryElements.sigmoid_colon.genes.distances.R.tsv

#Calculate the mean 
Rscript -e 'mean(as.numeric(readLines("stdin")))' < analyses/peaks.analysis/regulatoryElements.sigmoid_colon.genes.distances.R.tsv 

#Calculate the median
Rscript -e 'median(as.numeric(readLines("stdin")))' < analyses/peaks.analysis/regulatoryElements.sigmoid_colon.genes.distances.R.tsv 


cut -f3 analyses/peaks.analysis/regulatoryElements.stomach.genes.distances.tsv > analyses/peaks.analysis/regulatoryElements.stomach.genes.distances.R.tsv


Rscript -e 'mean(as.numeric(readLines("stdin")))' < analyses/peaks.analysis/regulatoryElements.stomach.genes.distances.R.tsv

Rscript -e 'median(as.numeric(readLines("stdin")))' < analyses/peaks.analysis/regulatoryElements.stomach.genes.distances.R.tsv 
```