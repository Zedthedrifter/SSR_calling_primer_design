#!/bin/bash
#SBATCH --job-name="Gpneu"
#SBATCH --export=ALL
#SBATCH --partition=medium
#SBATCH --cpus-per-task=16
#SBATCH --mem=10G 

function download_ENA {

OUTDIR=$1
SPECIES=$2
START=$3
END=$4
CHROM_ACC=$5

OUTFILE=${OUTDIR}/${SPECIES}_chromosome.fasta
    # Only download if file doesn't exist or is empty
    if [ ! -f $OUTFILE ] || [ ! -s $OUTFILE ]; then
        for i in $(seq $START $END); do
            wget https://www.ebi.ac.uk/ena/browser/api/fasta/${CHROM_ACC}${i}.1 -O - >> $OUTFILE
        done
    else
        echo "dataset already downloaded $OUTFILE, skipping..."
    fi
}
#===========================================================================

#CAPTUS: clean reads and assembly
function captus_assembly {

INDIR=$1

cd $INDIR/.. #got to the directory just above the result directory in use
#captus clean -r $INDIR #
#mem=30G
captus assemble -r $WORKDIR/01_clean_reads \
                --k_list 31,39,47,63,79,95 \
                --overwrite \
                --ram 30  

#read length=101. reduce kmer size to 95 at most
#the general structure of captus output:RESULT3
cd - #go back to the script directory
}

#===========================================================================

#BUSCO
function busco_assess {

INFILE=$1
OUTDIR=$2

busco -i $INFILE -o $OUTDIR -m genome -c 32 -l eudicotyledons_odb12 -r
}

#===========================================================================

#QUAST de novo assembly evaluation
function quast_assess {

INFILE=$1
OUTDIR=$2

quast.py $INFILE -o $OUTDIR  
}


#===========================================================================

#SSR detection
function MISA_SSR {

INFILE=$1

#remove reads <400 bp
seqtk seq -L 400 $INFILE > ${INFILE/fasta/filtered.fa}
#
misa.pl ${INFILE/fasta/filtered.fa}
}

function extract_flanked_SSR {

INDIR=$1
OUTDIR=$2
flank_size=150

#for INFILE in $(ls $RESULT2|grep captus-asm); \
for INFILE in $(ls $INDIR|grep .fasta); \
   do ./extract_flanked.iter.py extract_ssr_with_flank \
      --contigs $INDIR/${INFILE/.fasta/.filtered.fa} \
      --misa $INDIR/${INFILE/.fasta/.filtered.fa.misa} \
      --outfile $OUTDIR/${INFILE/.fasta/.ssr.fa} \
      --flank $flank_size; \
   done
}
#===========================================================================

#primer design
function make_primer {

INDIR=$1
OUTDIR=$2
INFILE=$3

primer3_core --output=$OUTDIR/${INFILE/io/primer.io} \
             --default_version=1 \
             --format_output $INDIR/$INFILE
}
#===========================================================================

#===========================================================================

function main {

#conda create -n captus -c bioconda -c conda-forge captus iqtree -y# T

#UNIVERSAL VARIABLES
env_name=captus 
USER=zedchen 
WORKDIR=$SCRATCH/G_pneumonanthe/CC03_2026
prefix=Gp

#CONSTANTS
sratools=$HOME/apps/manual/sratoolkit.3.2.1-ubuntu64/bin/
pip=$HOME/apps/env/easy353/bin/pip
STAR=$HOME/apps/RNA_polish/bin/STAR/bin/Linux_x86_64/STAR
#subdirectories
DATA=/home/zchen/projects/rbge/Data_download/AF_2026_A
RESULT1=$WORKDIR/01_clean_reads #created by captus
RESULT2=$WORKDIR/02_assemblies #created by captus
RESULT3=$WORKDIR/03_BUSCO
RESULT4=$WORKDIR/04_SSRs
RESULT5=$WORKDIR/05_Primers

#######################
function setup_dir {

mkdir $WORKDIR
mkdir $RESULT3
mkdir $RESULT4
mkdir $RESULT5

}
setup_dir

#STEP_1 DOWNLOAD
#get a reference genome for Gentiana
#download_ENA $HOME/projects/rbge/zedchen/References/miscellaneous/ Gentiana_crassa 66 78 CM1348

#STEP_2 CAPTUS ASSEMBLY
#captus_assembly $DATA
#MANUALLY MOVE
#for i in $(ls $RESULT2|grep captus-asm); do mv $RESULT2/$i/*/assembly.fasta $RESULT4/${i/__captus-asm/}.fasta; done

#STEP_3 BUSCO
#run in env Busco
#busco_assess $RESULT4/..... $RESULT3

#quast_assess $infile $

#STEP_4 SSR detection: run in base. seqtk is installed in base and MISA is universal
#for i in $(ls $RESULT4/alpine.fasta); do MISA_SSR $i; done #files will be saved to the same directory as the input file
#cp $HOME/projects/rbge/zedchen/References/miscellaneous/Gentiana_crassa_chromosome.fasta $RESULT4
#MISA_SSR $RESULT4/Gentiana_crassa_chromosome.fasta


#STEP_5: SEQ EXTRACTION
extract_flanked_SSR $RESULT4 $RESULT5

#STEP_5: IDENTIFY CONSERVED SSR 
function detect_conserved {

flank=$1

#this one runs ./extract_flanked.py 
./detect_conserved_SSR.py  $RESULT4/alpine.filtered.fa $RESULT4/alpine.filtered.fa.misa alpine \
                           $RESULT4/norway.filtered.fa $RESULT4/norway.filtered.fa.misa norway \
                           $flank
}

#detect_conserved 150
#detect_conserved 100

#STEP_6: MAKE PRIMER: RUN IN env: primer3
function primer3 {
#indir outdir infile
for io in $(ls $RESULT4/*io); do file=${io/$RESULT4/}; echo $file; make_primer $RESULT4 $RESULT5 $file; done
#make_primer $RESULT4 $RESULT5 compare_SSR_same_unit_150.io

make_primer $RESULT4 $RESULT5 compare_SSR_same_unit_150.io

#STEP_7: CLEAN UP OUTPUT
for io in $(ls $RESULT5/*io) ; do \
cat $io |grep 'PRIMER PICKING RESULTS FOR' > tmp1.txt; \
cat $io |egrep ^'LEFT PRIMER' > tmp2.txt; \
cat $io |egrep ^'RIGHT PRIMER' > tmp3.txt; \
cat $io |egrep ^'SEQUENCE SIZE' > tmp4.txt; \
cat $io |egrep ^'INCLUDED REGION SIZE' > tmp5.txt; \
cat $io |egrep ^'PRODUCT SIZE' > tmp6.txt; \
paste tmp1.txt tmp2.txt tmp3.txt tmp4.txt tmp5.txt tmp6.txt -d ' '> ${io/io/txt}; 
rm tmp*; done

for txt in $(ls $RESULT5/*txt) ; do \
awk '
BEGIN {OFS=","}
{ 
    # Remove trailing/leading spaces and compress multiple spaces
    gsub(/^[ \t]+|[ \t]+$/, "");
    gsub(/[ \t]+/, " ");

    # Process each field and build output line\
    output = ""
    for (i=1; i<=NF; i++) { 
        if ($i != "" && $i != " ") {
            if (output != "") output = output OFS
            output = output $i
        }
    }
    print output
}' $txt > ${txt/txt/csv}; done
}
#but the curation of CSV is manual. i can do it in python easily but that will include too many files

}

main