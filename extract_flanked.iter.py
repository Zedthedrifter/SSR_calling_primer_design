#!/usr/bin/env python3

from os import system
import os
import subprocess as sbp
import argparse
from Bio import SeqIO
from Bio import Align
from Bio.SeqRecord import SeqRecord

###############################################
#standard input: ./extract_flanked.py xx.filtered.fasta xx.filtered.fasta.misa prefix desired_flank_size
###############################################

def extract_ssr_with_flank(contigs,misa,outfile,flank=150):
  #IMPORT FASTA FILE
  seqs=SeqIO.to_dict(SeqIO.parse(contigs,'fasta'))
  #print(seqs.keys())
  count,flank=0,int(flank)
  output=open(outfile,'w')
  primer3_infile=open(f"{outfile.replace('.fasta','').replace('.fa','')}.primer3.in",'w')
  #ITER
  keys=['ID', 'SSR nr.','SSR type','SSR', 'size', 'start', 'end']
  with open(misa) as handle:
    #keys=[x for x in next(handle).strip('\n').split('\t') if x !='']
    for  i,line in enumerate(handle):
      if len(line) < 1000:
        #GET ONE SSR RECORD
        misa_dict={a:b for a,b in zip(keys,[x for x in line.strip('\n').split(' ') if x !=''])}
        misa_dict={k:int(v) if k in ['size', 'start', 'end'] else v for k,v in misa_dict.items()}
        #print(misa_dict)
        #CHROMOSOME NAME
        chrm='_'.join(misa_dict['ID'] .split('_')[:2])
        ssr=f'{chrm}_{misa_dict["start"]}_{misa_dict["end"]}'
        if misa_dict['start']<flank:
          print(f'Discard {ssr} due to no enough space for upstream flank: {misa_dict["start"]} < {flank}')
        elif misa_dict['end']+flank > len(seqs[chrm].seq):
          print(f'Discard {ssr} due to no enough space for downstream flank: {misa_dict["end"]+flank}>{len(seqs[chrm].seq)}')
        else:
          count+=1
          seq = seqs[chrm][misa_dict['start']-flank:misa_dict['end']+flank]
          record=[SeqRecord(seq.seq,id=ssr,name='',description='')]
          line='SEQUENCE_ID='+f"{ssr}"+'\nSEQUENCE_TEMPLATE='+str(seq.seq)+'\n'+f"SEQUENCE_TARGET={flank}-1,{misa_dict['size']}"+'\n=' 
          #print(misa_dict)
          #print(record)
          SeqIO.write(record,output,'fasta')
          primer3_infile.write(line+'\n')
          
  print(f"{count} SSRs have over {flank} bp flanking regions and are selected")
  
#reformatting io files to a nice csv (who designed io format? such horrible thing)
def reformat_io(infile,contigs,misa,outfile,sample):
  print(f"PROCESSING {sample} {contigs}")
  seqs=SeqIO.to_dict(SeqIO.parse(contigs,'fasta'))
  ssr_keys=['ssr','contig','start_on_contig','end_on_contig']
  misa_keys=['ID', 'SSR nr.','SSR type','SSR', 'size', 'start', 'end']
  primer_keys=['start','primer_length','Tm','GC','any','3_prime','seq']
  first=0
  primer_csv=open(outfile,'w')
  with open(infile) as handle:
    for l in handle:
      if l.startswith('PRIMER'):
        ssr=l.strip('\n').replace('PRIMER PICKING RESULTS FOR ','')
        contig='_'.join(ssr.split('_')[:-2])
        start=ssr.split('_')[-2]
        end=ssr.split('_')[-1]
        ssr_record={k:v for k,v in zip (ssr_keys,[ssr,contig,start,end])}
        #GET MISA record
        misaline=sbp.check_output(f"egrep '^{contig}.*{start}.*{end}$' {misa}",shell=True).decode().strip('\n')
        misa_dict={a:b for a,b in zip(misa_keys,[x for x in misaline.strip('\n').split(' ') if x !=''])}
        ssr_record['MOTIF_LENGTH']=misa_dict['size']
        ssr_record['MOTIF']=misa_dict['SSR'].split(')')[0].replace('(','')
        ssr_record['REPEAT#']=misa_dict['SSR'].split(')')[1]
        #print(ssr_record)
      elif 'LEFT PRIMER' in l:
        left=[i for i in l.strip('\n').split(' ') if i !=''][-7:]
        left={k: v for k,v in zip(primer_keys,left)}
        #print(left)
      elif 'RIGHT PRIMER' in l:
        right=[i for i in l.strip('\n').split(' ') if i !=''][-7:]
        right={k: v for k,v in zip(primer_keys,right)}
        ssr_record['target_length']=int(right['start'])-int(left['start'])+1
        ssr_record['target_seq']=str(seqs[ssr].seq)
        #prepare output
        heading=list(ssr_record.keys())+[f"left_{k}" for k in list(left.keys())]+[f"right_{k}" for k in list(right.keys())]
        primer=list(ssr_record.values())+list(left.values())+list(right.values())
        #write output
        if first==0:
          primer_csv.write(','.join(heading)+'\n')
          primer_csv.write(','.join(str(v) for v in primer)+'\n')
          first+=1
        else:
          primer_csv.write(','.join(str(v) for v in primer)+'\n')
        print(len(heading),len(primer))
        print(primer)
        
        

###############################################
#OTHER USEFUL FUNCTIONS

#==========================================================
#now making the execution function  
def main():
  count=0
  parser = argparse.ArgumentParser(description="Python script with multiple executable functions")
  subparsers = parser.add_subparsers(dest='command', help='Available commands')
  
  # Common arguments that will be reused
  common_args = argparse.ArgumentParser(add_help=False)
  common_args.add_argument('--infile', help='input files, in general', metavar='infile')
  common_args.add_argument('--sample', help='input sample, in general', metavar='sample')
  common_args.add_argument('--contigs', help='Name of the genome assembly, filtered.fasta', metavar='contigs')
  common_args.add_argument('--misa', help='Name of the misa output', metavar='misa')
  common_args.add_argument('--outfile', help='outfile of the SSR output', metavar='outfile')
  common_args.add_argument('--flank', help='Required length of flanking region of the SSR', metavar='flank')
  
  #PARSE EACH FUNCTION
  #extract ssrs
  extract_ssr_parser=subparsers.add_parser('extract_ssr_with_flank', parents=[common_args],help='find and output species specific SNPs', 
                                    usage = 'not yet written')
  extract_ssr_parser.set_defaults(func=extract_ssr_with_flank)
  #
  #extract ssrs
  reformat_io_parser=subparsers.add_parser('reformat_io', parents=[common_args],help='reformat_io files', 
                                    usage = 'not yet written')
  reformat_io_parser.set_defaults(func=reformat_io)
  #
  #parse arguments
  args = parser.parse_args()

  if not args.command:
    parser.print_help()
    sys.exit(1)
  
  # Prepare common kwargs for the function call
  kwargs = {k: v for k, v in vars(args).items() 
              if k in ['contigs', 'misa', 'outfile','flank', 'csv', 'rename','infile','sample'] 
              and v is not None}
   
  # Call the appropriate function
  args.func(**kwargs)
    

if __name__ == '__main__': 
  main()
