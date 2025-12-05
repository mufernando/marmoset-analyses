# PATH TO VCFS

T2T = "/home/groups/ConradLab/primeseq/42/@files/sequenceOutputPipeline/SequenceOutput_2025-05-16_17-30-01/T2T_40.gfiltered.filtered.annotated.vcf.gz"
calJac4 = "/home/groups/ConradLab/primeseq/42/@files/sequenceOutputs/caljac4_40.gfiltered.filtered.annotated.vcf.gz"
PED = "/home/groups/ConradLab/primeseq/42/@files/sequenceOutputPipeline/SequenceOutput_2025-05-29_13-44-54/laboratory.subjects.ped"

Note that I had to edit the PED file to remove the rows where sire/dam were zeros because Picard does not like it.

# Command to run MendelianViolation

picard FindMendelianViolations -I /home/groups/ConradLab/primeseq/42/@files/sequenceOutputPipeline/SequenceOutput_2025-05-16_17-30-01/T2T_40.gfiltered.filtered.annotated.vcf.gz -PED laboratory.subjects.ped -O report_mvs_T2T_rightsexchroms -FEMALE_CHROMS CM111807.1 -MALE_CHROMS CM111808.1 --VCF_DIR /home/users/rodrigmu/mprojects/marmoset-analyses/T2T_analyses/T2T_MVs/

For the calJac, I considered removing the small contigs
bcftools view -h /home/groups/ConradLab/primeseq/42/@files/sequenceOutputs/caljac4_40.gfiltered.filtered.annotated.vcf.gz | grep "^##contig" | sed -E "s/.+ID=(chr[^,]+),.*/\1/g" | grep "NW" | paste -s -d ","
But this doesn't work because PICARD passes SKIP_CHROMS afterwards..


picard FindMendelianViolations -I /home/groups/ConradLab/primeseq/42/@files/sequenceOutputs/caljac4_40.gfiltered.filtered.annotated.vcf.gz -PED laboratory.subjects.ped -O report_mvs_calJac4 --VCF_DIR /home/users/rodrigmu/mprojects/marmoset-analyses/T2T_analyses/calJac4_MVs/

# Command to get AFs in tsv

bcftools query -i 'FILTER="PASS" && TYPE="snp" && N_ALT=1' -f '%ID\t%CHROM\t%POS\t%INFO/AF\n' /home/groups/ConradLab/primeseq/42/@files/sequenceOutputPipeline/SequenceOutput_2025-05-16_17-30-01/T2T_40.gfiltered.filtered.annotated.vcf.gz > T2T_afs.tsv &
