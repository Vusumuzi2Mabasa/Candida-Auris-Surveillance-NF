nextflow.enable.dsl=2
params.reads='cache/public'
params.reference='cache/public/c_auris_test.fasta'
params.outdir='results/public_reads'
process INDEX {
 input: path reference
 output: path 'reference.fa*'
 script:
 """
 cp ${reference} reference.fa
 bwa index reference.fa
 samtools faidx reference.fa
 """
}
process READ_QC_AND_CALLS {
 publishDir params.outdir,mode:'copy',pattern:'*.json'
 publishDir params.outdir,mode:'copy',pattern:'*.tsv'
 input: tuple val(id),path(r1),path(r2)
 path reference
 output: path "${id}.json"
 path "${id}.tsv"
 path "${id}.callability.tsv"
 path "${id}.variants.tsv"
 script:
 """
 fastp -i ${r1} -I ${r2} -o clean1.fq.gz -O clean2.fq.gz --thread 2 --json ${id}.json --html qc.html
 bwa mem -t 2 reference.fa clean1.fq.gz clean2.fq.gz | samtools sort -@ 2 -m 128M -o sorted.bam
 samtools index sorted.bam
 samtools coverage sorted.bam > ${id}.tsv
 bcftools mpileup -Ou -f reference.fa -q 30 -Q 20 -a FORMAT/DP sorted.bam | bcftools call -m -v --ploidy 1 -Oz -o calls.vcf.gz
 bcftools view -i 'QUAL>=20 && FORMAT/DP>=5' calls.vcf.gz -Oz -o filtered.vcf.gz
 bcftools index filtered.vcf.gz
 printf 'chrom\\tposition\\tref\\talt\\tqual\\tdepth\\n' > ${id}.variants.tsv
 bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%QUAL[\\t%DP]\\n' filtered.vcf.gz >> ${id}.variants.tsv
 samtools depth -aa -Q 30 sorted.bam | awk 'BEGIN{n=0;pass=0}{n++;if(\$3>=5)pass++}END{print "sample\\tpositions\\tdepth5_sites\\tcallable_fraction\\tphylogeny_eligible";print "${id}\\t"n"\\t"pass"\\t"pass/n"\\t"(pass/n>=0.90)}' > ${id}.callability.tsv
 """
}
workflow {
 reads=Channel.fromFilePairs("${params.reads}/*_{1,2}.fastq.gz",flat:true)
 ref=INDEX(file(params.reference))
 READ_QC_AND_CALLS(reads,ref.collect())
}
