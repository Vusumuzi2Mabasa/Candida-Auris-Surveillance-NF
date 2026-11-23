nextflow.enable.dsl=2
params.outdir='results'
params.reps=100
params.rscript='Rscript'
params.windows_r=false
params.iqtree='iqtree2'
process SIMULATE {
 publishDir params.outdir,mode:'copy'
 input: path source
 output: path 'simulation'
 script:
 def src=params.windows_r ? "\$(wslpath -w ${source})" : "${source}"
 def dest=params.windows_r ? '\$(wslpath -w "$PWD/simulation")' : 'simulation'
 """
 "${params.rscript}" --vanilla "${src}" "${dest}" ${params.reps}
 """
}
process PHYLOGENY {
 publishDir "${params.outdir}/phylogeny",mode:'copy'
 input: path simulation
 output: path 'synthetic_ml.*'
 script:
 """
 ${params.iqtree} -s ${simulation}/synthetic_alignment.fasta -m GTR+G -B 1000 -T 2 --seed 20261123 --prefix synthetic_ml
 """
}
workflow { s=SIMULATE(file("${projectDir}/scripts/simulate.R")); PHYLOGENY(s) }
