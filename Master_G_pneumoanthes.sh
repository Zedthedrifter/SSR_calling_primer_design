#!/bin/bash

function main {

#conda create -n captus -c bioconda -c conda-forge captus iqtree -y# T

#UNIVERSAL VARIABLES
WORKDIR=$SCRATCH/G_pneumonanthe/CC03_2026
SCRIPTS=/mnt/shared/projects/rbge/zedchen/SSR_calling/G_pneumonanthe_2026
METADATA=$SCRIPTS/gentiana_genome_sample_data.csv
CHROMS=$SCRIPTS/CHROMOSOMES.csv
prefix=Gp

#CONSTANTS
sratools=$HOME/apps/manual/sratoolkit.3.2.1-ubuntu64/bin/
pip=$HOME/apps/env/easy353/bin/pip
STAR=$HOME/apps/RNA_polish/bin/STAR/bin/Linux_x86_64/STAR
#awk '/^>/ {print ">chrm_" ++c; next} 1' $REF > /mnt/shared/projects/rbge/zedchen/References/miscellaneous/Gentiana_crassa_chromosome.renamed.fasta #change the name to chrm_1, chrm_2, etc
REF=/mnt/shared/projects/rbge/zedchen/References/miscellaneous/Gentiana_crassa_chromosome.renamed.fasta #>ENA|CM134878|CM134878.1 Gentiana crassa subsp. rigescens isolate LY-2025 
#subdirectories
DATA=$HOME/projects/rbge/Data_download/AF_2026_A/X204SC26024571-Z01-F001_02/01.RawData/CC03_lib/
RESULT1=$WORKDIR/01_clean_reads #created by captus
RESULT1a=$WORKDIR/01_clean_fastp
RESULT2=$WORKDIR/02_CAPTUS #created by captus
RESULT2a=$WORKDIR/02_SPADES
RESULT2b=$WORKDIR/02_MEGAHIT
RESULT3=$WORKDIR/03_READ_SPLIT
RESULT4=$WORKDIR/04_SSRs
RESULT5=$WORKDIR/05_Primers

#######################
function setup_dir {

mkdir $WORKDIR
mkdir $RESULT2a
mkdir $RESULT2b
mkdir $RESULT3
mkdir $RESULT4
mkdir $RESULT5

}
setup_dir

#STEP_0 DOWNLOAD
#get a reference genome for Gentiana
#download_ENA $HOME/projects/rbge/zedchen/References/miscellaneous/ Gentiana_crassa 66 78 CM1348

#CONFIG
$HOME/apps/conda/bin/conda init


#WORKFLOW ========================================================
#STEP 0: cleaning ARRAY
#CAPTUS CLEAN
function captus_clean {

source $HOME/apps/conda/bin/activate captus

JOB=$(sbatch --array=2 \
              --cpus-per-task=8 \
              --mem=8G \
              --job-name="CLEANING" \
              $SCRIPTS/SSR_functions.sh captus_clean $METADATA $DATA $RESULT1  \
              | awk '{print $4}')
echo "Job $JOB submitted"
}
#ALTERNATIVE: FASTP CLEAN
function fastp_clean {

source $HOME/apps/conda/bin/activate salix

JOB=$(sbatch --array=2 \
              --cpus-per-task=8 \
              --mem=8G \
              --job-name="CLEANING" \
              $SCRIPTS/SSR_functions.sh fastp_qc $METADATA $DATA $RESULT1a  \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

#STEP 1: assembly ARRAY
function captus_assemble {

source $HOME/apps/conda/bin/activate captus

JOB=$(sbatch --array=2 \
              --cpus-per-task=8 \
              --mem=200G \
              --job-name="ASSEMBLY" \
              $SCRIPTS/SSR_functions.sh captus_assembly $METADATA $RESULT1a $RESULT2  \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

#TRY ASSEMBLY WITH SPADES
function spades_assemble {

source $HOME/apps/conda/bin/activate salix

JOB=$(sbatch --array=2 \
              --cpus-per-task=8 \
              --mem=200G \
              --job-name="SPADES" \
              $SCRIPTS/SSR_functions.sh assembly_spade $METADATA $RESULT1a $RESULT2a $REF  \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

#TRY ASSEMBLY WITH MEGAHIT
function megahit_assemble_failed {

source $HOME/apps/conda/bin/activate captus

JOB=$(sbatch --array=2 \
              --cpus-per-task=8 \
              --mem=50G \
              --job-name="megahit" \
              $SCRIPTS/SSR_functions.sh assembly_megahit $METADATA $RESULT1a $RESULT2b  \
              | awk '{print $4}')
echo "Job $JOB submitted"
}
#TRY MAPPING AND SUBSAMPLING BY CHROMOSOMES
#ARRAY BY CHROMOES==========================================================================================================
#STEP 1: MAP

function bwa_map {

source $HOME/apps/conda/bin/activate snps_test

#bwa index $REF
#for a long job, as it to send an email notification
JOB=$(sbatch --array=2 \
              --cpus-per-task=16 \
              --mem=80G \
              --job-name="bwa_map" \
              --partition=long \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/SSR_functions.sh bwa_map $METADATA $RESULT1a $RESULT3 $REF \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

function unmapped_extract {

source $HOME/apps/conda/bin/activate snps_test

#bwa index $REF
#for a long job, as it to send an email notification
JOB=$(sbatch  --array=2 \
              --cpus-per-task=16 \
              --mem=80G \
              --job-name="unmapped_extract" \
              --partition=medium \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/SSR_functions.sh unmapped_extract $METADATA $RESULT3 \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

#STEP 2: SPLIT 
function chrm_split {

source $HOME/apps/conda/bin/activate snps_test

#bwa index $REF

JOB=$(sbatch --array=1-13%4 \
              --cpus-per-task=8 \
              --mem=16G \
              --job-name="chrm_split" \
              $SCRIPTS/SSR_functions.sh chrm_split $CHROMS $RESULT3/CC03_lib/CC03_lib.sorted.bam $RESULT3/CC03_lib $REF \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

#STEP 3: ASSEMBLY WITH MEGAHIT
function megahit_assemble {

source $HOME/apps/conda/bin/activate captus

JOB=$(sbatch --array=1-13%8 \
              --cpus-per-task=8 \
              --mem=16G \
              --job-name="megahit" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/SSR_functions.sh assembly_megahit $CHROMS $RESULT3/CC03_lib $RESULT2b  \
              | awk '{print $4}')
echo "Job $JOB submitted"

}


#STEP 4: SCAFFOLDING: RAGTAG: OPTIONAL

function ragtag_scaffolding {

source $HOME/apps/conda/bin/activate ragtag
#FIRST COLLECT ALL CONTIGS TOGETHER
JOB=$(sbatch --array=1-13 \
              --cpus-per-task=16 \
              --mem=16G \
              --job-name="ragtag" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/SSR_functions.sh ragtag_scaffolding $CHROMS $RESULT2b $RESULT2b $REF \
              | awk '{print $4}')
echo "Job $JOB submitted"
}
#==========================================================================================================
#STEP_2 ASSEMBLY ASSESSMENT

#BUSCO
function BUSCO_assess {

source $HOME/apps/conda/bin/activate Busco

JOB=$(sbatch --array=2 \
              --cpus-per-task=4 \
              --mem=8G \
              --job-name="busco_assess" \
              $SCRIPTS/SSR_functions.sh busco_assess $METADATA $RESULT2 $RESULT3  \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

#STEP 5: misa

function misa_SSR_extract {

source $HOME/apps/conda/bin/activate salix #surprise. misa.pl is found in salix env

JOB=$(sbatch --array=1-13 \
              --cpus-per-task=4 \
              --mem=500M \
              --job-name="misa_extract_ssr" \
              $SCRIPTS/SSR_functions.sh MISA_SSR $CHROMS $RESULT2b $RESULT4  \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

#STEP 6: extract flanked

function SSR_fasta_extract {

source $HOME/apps/conda/bin/activate salix #surprise. misa.pl is found in salix env

JOB=$(sbatch --array=1-13 \
              --cpus-per-task=4 \
              --mem=500M \
              --job-name="extract_flanked_SSR" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/SSR_functions.sh extract_flanked_SSR $CHROMS $RESULT2b $RESULT4  \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

#STEP 7: PRIMER DESIGN
function make_primer {

source $HOME/apps/conda/bin/activate primer3

JOB=$(sbatch --array=1-13 \
              --cpus-per-task=4 \
              --mem=500M \
              --job-name="make_primer" \
              $SCRIPTS/SSR_functions.sh make_primer $CHROMS $RESULT4 $RESULT5  \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

function reformat_io {

source $HOME/apps/conda/bin/activate primer3

JOB=$(sbatch --array=1-13 \
              --cpus-per-task=4 \
              --mem=500M \
              --job-name="reformat_io" \
              $SCRIPTS/SSR_functions.sh reformat_io $CHROMS $RESULT5 $RESULT4 \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

#
function split_unmapped {

source $HOME/apps/conda/bin/activate snps_test

JOB=$(sbatch --array=14 \
              --cpus-per-task=4 \
              --mem=4G \
              --job-name="split_unmapped" \
              $SCRIPTS/SSR_functions.sh split_unmapped $CHROMS $RESULT3/CC03_lib $RESULT3/CC03_lib \
              | awk '{print $4}')
echo "Job $JOB submitted"
}

function megahit_assemble_unmapped {

source $HOME/apps/conda/bin/activate captus

JOB=$(sbatch --array=15-24 \
              --cpus-per-task=8 \
              --mem=20G \
              --job-name="megahit" \
              --mail-user=zchen@rbge.org.uk \
              --mail-type=END,FAIL \
              $SCRIPTS/SSR_functions.sh assembly_megahit $CHROMS $RESULT3/CC03_lib/CC03_lib_unmap_split $RESULT2b  \
              | awk '{print $4}')
echo "Job $JOB submitted"

}
#EXECUTE =============================================================

#ACTUALLY USED
#fastp_clean
#bwa_map
#unmapped_extract
#split_unmapped
#chrm_split
#megahit_assemble
megahit_assemble_unmapped
#ragtag_scaffolding
#misa_SSR_extract
#SSR_fasta_extract
#make_primer
#reformat_io

#HISTORY
#captus_clean
#captus_assemble
#spades_assemble
#BUSCO_assess

}

main