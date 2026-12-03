#!/bin/bash
#SBATCH --job-name=LaxOa_pipeline
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=24:00:00
#SBATCH --output=/scratch/ad16566/Khyathi_data/logs/LaxOa_pipeline_%j.out
#SBATCH --error=/scratch/ad16566/Khyathi_data/logs/LaxOa_pipeline_%j.err
#SBATCH --mail-user=ad16566@uga.edu
#SBATCH --mail-type=END,FAIL

module purge
module load R/4.4.1-gfbf-2023b            
module load minimap2/2.29-GCCcore-13.3.0    

cd /scratch/ad16566/Khyathi_data
Rscript /scratch/ad16566/Khyathi_data/scripts/LaxOa_pipeline.R