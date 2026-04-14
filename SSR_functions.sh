#!/bin/bash

##########################################################################################################
function captus_clean {

INDIR=$1
OUTDIR=$2
SAMPLE=$3

#ANALYSIS
ls $INDIR/${SAMPLE}_R1.fq.gz #now fine
captus clean --reads $INDIR/${SAMPLE}_R1.fq.gz $INDIR/${SAMPLE}_R2.fq.gz \
             --out $OUTDIR \
             --overwrite
}

#FUNCTION FASTP CLEAN
function fastp_qc {

#SKIP TRIM ADAPTOR
#annotion
INDIR=$1
OUTDIR=$2
SAMPLE=$3

fastp -i ${INDIR}/${SAMPLE}_R1.fq.gz -I ${INDIR}/${SAMPLE}_R2.fq.gz \
      -o ${OUTDIR}/${SAMPLE}_R1.fq.gz   -O ${OUTDIR}/${SAMPLE}_R2.fq.gz \
      --unpaired1 ${OUTDIR}/${SAMPLE}_unpaired1.fq.gz \
      --unpaired2 ${OUTDIR}/${SAMPLE}_unpaired2.fq.gz \
      -h ${OUTDIR}/${SAMPLE}.html \
      --json ${OUTDIR}/${SAMPLE}.json \
      --detect_adapter_for_pe \
      --qualified_quality_phred 20 \
      --unqualified_percent_limit 40\
      -c \
      --cut_front \
      --cut_front_mean_quality 20 \
      --cut_tail \
      --cut_front_mean_quality 20 \
      --cut_right \
      --cut_right_window_size 4 \
      --cut_right_mean_quality 20 \
      --length_required 36 \
      --trim_poly_g \
      --thread 8 \
      > ${OUTDIR}/${SAMPLE}.fastp.log

rm -f ${OUTDIR}/${SAMPLE}_unpaired*.fq.gz ${OUTDIR}/${SAMPLE}.json
#GENERATE fastqc report. optional
fastqc ${OUTDIR}/${SAMPLE}_R1.fq.gz ${OUTDIR}/${SAMPLE}_R2.fq.gz

# Enable 5' trimming (LEADING equivalent)
# Quality threshold for 5' trim
# Enable 3' trimming (TRAILING equivalent)
# Quality threshold for 3' trim
# Enable sliding window trim (SLIDINGWINDOW equivalent)
# Window size = 4
# Mean quality threshold = 15
# MINLEN equivalent
#--trim_poly_g                    force polyG tail trimming, by default trimming is automatically enabled for Illumina NextSeq/NovaSeq data
}

#MAPPING AND SPLITTING INTO BINS
function bwa_map {

INDIR=$1
OUTDIR=$2
REF=$3
SAMPLE=$4

mkdir $OUTDIR/${SAMPLE}
echo 'RUNNING BWA MAPPING ON' ${SAMPLE}
bwa mem $REF \
        ${INDIR}/${SAMPLE}_R1.fq.gz \
        ${INDIR}/${SAMPLE}_R2.fq.gz \
        -t 16 \
        -k 20 |\
        samtools view -Sbh -@ 8 -o $OUTDIR/${SAMPLE}/${SAMPLE}.all.bam



#MAPPED READS
#add heading manually to bwa outputs
  samtools view $OUTDIR/${SAMPLE}/${SAMPLE}.all.bam -Sbh -F 4 -f 3 -@ 8 \
 |samtools addreplacerg \
         -r "ID:${SAMPLE}" \
         -r "SM:${SAMPLE}" \
         -r "LB:${SAMPLE}" \
         -r "PL:ILLUMINA" \
         -O bam \
         -o - \
         - \
 | samtools sort  -@ 8 -o $OUTDIR/${SAMPLE}/${SAMPLE}.sorted.bam

#INDEX
echo 'RUNNING SAMTOOLS INDEXING ON' ${SAMPLE}
samtools index $OUTDIR/${SAMPLE}/${SAMPLE}.sorted.bam
#rm $OUTDIR/${SAMPLE}.all.bam

}

function unmapped_extract {

OUTDIR=$1
SAMPLE=$2

#UNMAPPED READS
samtools view $OUTDIR/${SAMPLE}/${SAMPLE}.all.bam -Sbh -f 4 -@ 8 \
 |samtools addreplacerg \
         -r "ID:${SAMPLE}" \
         -r "SM:${SAMPLE}" \
         -r "LB:${SAMPLE}" \
         -r "PL:ILLUMINA" \
         - \
         -O bam \
         -o $OUTDIR/${SAMPLE}/${SAMPLE}.unmap.bam
#CONVERT TO FASTQ
samtools fastq -1 $OUTDIR/${SAMPLE}/${SAMPLE}_unmap_R1.fq -2 $OUTDIR/${SAMPLE}/${SAMPLE}_unmap_R2.fq $OUTDIR/${SAMPLE}/${SAMPLE}.unmap.bam
gzip $OUTDIR/${SAMPLE}/${SAMPLE}_unmap_R1.fq $OUTDIR/${SAMPLE}/${SAMPLE}_unmap_R2.fq
}

#ARRAY BY CHROMOSOME: splitting the original reads into bins by mapping to reference chromosome
function chrm_split {

BAM=$1
OUTDIR=$2
REF=$3
SAMPLE=$4

CHRM=$SAMPLE #JUST RENMA VARIABLE

samtools view -b $BAM $CHRM > $OUTDIR/${CHRM}.bam
samtools fastq -1 $OUTDIR/${CHRM}_R1.fq -2 $OUTDIR/${CHRM}_R2.fq $OUTDIR/${CHRM}.bam
gzip $OUTDIR/${CHRM}_R1.fq $OUTDIR/${CHRM}_R2.fq
rm $OUTDIR/${CHRM}.bam

}

#ASSEMBLY
function captus_assembly {

INDIR=$1
OUTDIR=$2
SAMPLE=$3

#ANALYSIS
ls $INDIR/${SAMPLE}_R1.fq.gz
captus assemble --reads $INDIR/${SAMPLE}_R1.fq.gz $INDIR/${SAMPLE}_R2.fq.gz \
                --out $OUTDIR \
                --k_list 49,69,89,109,129 \
                --min_count 3 \
                --prune_level 2 \
                --tmp_dir $OUTDIR/${SAMPLE} \
                --ram 180 \
                --overwrite

#                --min_contig_len 400 \

rm -rf $OUTDIR/${SAMPLE}
mv $OUTDIR/${SAMPLE}__captus-asm/01_assembly/assembly.fasta $OUTDIR/${SAMPLE}_assembly.fasta
#it's important to keep temporary folders independent of each other when you run things in parallel
}

#ASSEMBLY WITH SPADES

function assembly_spade {

INDIR=$1
OUTDIR=$2
REF=$3
SAMPLE=$4 

echo $OUTDIR

spades.py --only-assembler \
          --trusted-contigs $REF \
          -1 $INDIR/${SAMPLE}_R1.fq.gz \
          -2 $INDIR/${SAMPLE}_R2.fq.gz \
          -k 23,31,49,69,89,109 \
          --careful \
          -t 8 \
          -m 180 \
          -o $OUTDIR
}

#ASSEMBLY WITH MEGAHIT DIRECTLY

function assembly_megahit {

INDIR=$1
OUTDIR=$2
SAMPLE=$3

#ANALYSIS
ls $INDIR/${SAMPLE}_R1.fq.gz

mkdir $OUTDIR/${SAMPLE}_tmp
rm -rf $OUTDIR/${SAMPLE}

megahit  -1 $INDIR/${SAMPLE}_R1.fq.gz \
         -2 $INDIR/${SAMPLE}_R2.fq.gz \
         --out-dir $OUTDIR/${SAMPLE} \
         --out-prefix $SAMPLE \
         --min-contig-len 400 \
         --tmp-dir $OUTDIR/${SAMPLE}_tmp \
         --k-list 49,69,89,109,129 \
         --no-mercy \
         --prune-level 2\
         --memory 50 \
         
rm -rf $OUTDIR/${SAMPLE}_tmp

}

#RAGTAG SCAFFOLDING
function ragtag_scaffolding {

INDIR=$1
OUTDIR=$2
REF=$3
SAMPLE=$4

INFILE=$INDIR/${SAMPLE}.contigs.fa

ragtag.py scaffold $REF $INFILE -o $OUTDIR/${SAMPLE} --aligner minimap2 -t 16 -u
#patch filling is probably introducing too much bias for similarity btw two genomes
#scaffolding is enough i think, just fill with NNNN
}

#BUSCO assess ASSEMBLY COMPLETENESS
function busco_assess {

INDIR=$1
OUTDIR=$2
SAMPLE=$3

INFILE=$INDIR/${SAMPLE}_assembly.fasta

busco -i $INFILE -o $OUTDIR -m genome -c 32 -l eudicotyledons_odb12 -r
}

#QUAST de novo assembly evaluation
function quast_assess {

INDIR=$1
OUTDIR=$2
SAMPLE=$3

INFILE=$INDIR/${SAMPLE}_assembly.fasta

quast.py $INFILE -o $OUTDIR  
}

#SSR detection
function MISA_SSR {

INDIR=$1
OUTDIR=$2
SAMPLE=$3

INFILE=$INDIR/${SAMPLE}/${SAMPLE}.contigs.fa
ls $INFILE
#
misa.pl ${INFILE}

#FILTER FOR SSRs WITH 6-20 REPEATS AND RE-RANK THE MISA OUTPUTS
#head -n 1 ${INFILE}.misa > $OUTDIR/${SAMPLE}.flt.ranked.misa
awk -F'\t' '
        NR > 1 {
        cnt = gsub(/\(/, "(", $4); 
        # Keep only lines with exactly one pair of parentheses (simple SSR)
        if (cnt == 1) {
         split($4,a, /[()]/); # a[1] empty, a[2]=motif, a[3]=repeat number
         n=a[3]; 
         if(n>=6 && n<=30) print;
         }
         }' ${INFILE}.misa \
| awk -F'\t' '{split($4, a, /[()]/); print a[3] "\t" $0}' \
|sort -k1,1nr -k6,6nr \
| awk -F'\t' '{OFS="\t"; $1=""; sub(/^\t/, ""); print}' > $OUTDIR/${SAMPLE}.flt.ranked.misa

#EXPLAINED:
#awk -F'\t'	Treat input as tab-separated fields.
#split($4, a, /[()]/)	Split the 4th field (e.g., (TA)5) on parentheses. a[1] is left part (empty), a[2] is motif (TA), a[3] is repeat count (5).
#print a[3] "\t" $0	Prepend the repeat count and a tab, then the original line.
#sort -k1,1nr -k6,6nr	Sort by the first field (the count) numerically in reverse order (largest first) then the sixth field (total size)
#cut -f2-  -d $'\t'-	Remove the first field (the count) and keep the original columns.


}

#SSR EXTRACTION
function extract_flanked_SSR {

CONTIG_DIR=$1
INDIR=$2
OUTDIR=$INDIR
SAMPLE=$3
flank_size=150

#for INFILE in $(ls $RESULT2|grep captus-asm); \

./extract_flanked.iter.py extract_ssr_with_flank \
      --contigs $CONTIG_DIR/${SAMPLE}/${SAMPLE}.contigs.fa \
      --misa $INDIR/${SAMPLE}.flt.ranked.misa \
      --outfile $OUTDIR/${SAMPLE}.SSR.fa \
      --flank $flank_size; 

#awk '/^>/ {if (seq) print seq "\n="; printf $0"\nSEQUENCE_TEMPLATE="; next} {seq=$0} END {print seq "\n="}' $OUTDIR/${SAMPLE}.SSR.fa > $OUTDIR/${SAMPLE}.SSR.io
}


#primer design
function make_primer {

INDIR=$1
OUTDIR=$2
SAMPLE=$3

primer3_core --output=$OUTDIR/${SAMPLE}.primers \
             --default_version=1 \
             --format_output \
             $INDIR/${SAMPLE}.SSR.primer3.in
}

#reformat primer design outputs
function reformat_io {

INDIR=$1
CONTIG_DIR=$2
SAMPLE=$3

grep -e 'PRIMER PICKING RESULTS' -e 'LEFT PRIMER' -e 'RIGHT PRIMER' $INDIR/${SAMPLE}.primers > $INDIR/tmp_${SAMPLE}.primers
./extract_flanked.iter.py reformat_io  --infile $INDIR/tmp_${SAMPLE}.primers \
                                       --sample $SAMPLE \
                                       --outfile $INDIR/${SAMPLE}.primers.csv \
                                       --contigs $CONTIG_DIR/${SAMPLE}.SSR.fa \
                                       --misa $CONTIG_DIR/${SAMPLE}.flt.ranked.misa
rm -f  $INDIR/tmp_${SAMPLE}.primers
}


#for unmapped fastq.gz. split with sqkit arbitrarily
function split_unmapped {

INDIR=$1
OUTDIR=$2

#TRIM THE FILES TO MATCH EACH OTHER
seqkit head 
seqkit split2 -1 $INDIR/${SAMPLE}_R1.fq.gz -2 $INDIR/${SAMPLE}_R2.fq.gz -p 10 -O $OUTDIR

}
#================================================================================
#USER INPUTS
MY_FUNCTION=$1 #YOU don't need this line. just a reminder of what the first variable means
METADATA=$2
#GET SAMPLE
SAMPLE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${METADATA} | cut -d ',' -f1)
echo $SAMPLE
# Check command-line argument and call the function
case "$1" in
    captus_clean)
        captus_clean $3 $4 $SAMPLE # 
        ;;
    bwa_map)
        bwa_map $3 $4 $5 $SAMPLE # 
        ;;
    unmapped_extract)
        unmapped_extract $3 $SAMPLE # 
        ;;
    split_unmapped)
        split_unmapped $3 $4 $SAMPLE # 
        ;;
    chrm_split)
        chrm_split $3 $4 $5 $SAMPLE # $SAMPLE CORRESPONDS TO EACH CHRM HERE 
        ;;
    captus_assembly)
        captus_assembly $3 $4 $SAMPLE # 
        ;;
    ragtag_scaffolding)
        ragtag_scaffolding $3 $4 $5 $SAMPLE # 
        ;;
    assembly_spade)
        assembly_spade $3 $4 $5 $SAMPLE # 
        ;;
    assembly_megahit)
        assembly_megahit $3 $4 $SAMPLE # 
        ;;
    fastp_qc)
        fastp_qc $3 $4  $SAMPLE # 
        ;;
    busco_assess)
        busco_assess $3 $4  $SAMPLE # 
        ;;
    quast_assess)
        quast_assess $3 $4  $SAMPLE # 
        ;;
    MISA_SSR)
        MISA_SSR $3 $4  $SAMPLE # 
        ;;
    extract_flanked_SSR)
        extract_flanked_SSR $3 $4 $SAMPLE # 
        ;;
    make_primer)
        make_primer $3 $4 $SAMPLE # 
        ;;
    reformat_io)
        reformat_io $3 $4 $SAMPLE # 
        ;;
    *)
        echo "Unknown function: $1: Usage: $0 {captus_clean|captus_assembly|fastp_qc} [args]"
        exit 1
        ;;
esac