#!/bin/bash
#PBS -q defaultQ
#PBS -N sra_extraction
#PBS -l select=1:ncpus=4:mem=32GB
#PBS -l walltime=25:00:00
#PBS -M kyle.ewart@sydney.edu.au
#PBS -m abe
#PBS -P RDS-FSC-WholeGenomeAssembly-RW

module load sratoolkit

wd=/scratch/WholeGenomeAssembly/hipp/IR
filename=SRR13627512

cd ${wd}

fasterq-dump --split-3 ${filename}
