from pathlib import Path
import csv,json
root=Path(__file__).resolve().parents[1]
def read(p):
 with p.open(newline='') as f:return list(csv.DictReader(f))
def table(headers,rows):return '\n'.join(['| '+' | '.join(headers)+' |','| '+' | '.join(['---']*len(headers))+' |']+['| '+' | '.join(map(str,r))+' |' for r in rows])
s=read(root/'results/simulation/summary.csv')
rows=[]
for x in s:
 if x['threshold']=='5':rows.append([x['scenario'],x['method'],f"{float(x['precision']):.3f}",f"{float(x['sensitivity']):.3f}",x['replicates']])
pub=read(root/'results/public_summary/public_read_callability.csv')
pubtable=table(['Demo sample','Reference positions','Depth at least 5','Callable fraction','Passes 90% gate'],[[x['sample'],x['positions'],x['depth5_sites'],f"{float(x['callable_fraction']):.4f}",x['phylogeny_eligible']] for x in pub])
passing=sum(float(x['callable_fraction'])>=.9 for x in pub)
text=r'''# Candida auris surveillance with synthetic outbreak benchmarks and public read QC

**Vusumuzi Mabasa**

**Independent research portfolio. The outbreak benchmark is entirely simulated. Public fungal reads are a separate, reduced CDC demonstration dataset, not a clinical validation cohort.**

## Abstract

We evaluated candidate genomic links under incomplete sampling, missing ward metadata and poor sequence quality, using 100 independently seeded synthetic populations. A separate fungal sequencing exercise processed four reduced public read pairs from CDC's MycoSNP demonstration resources with fastp, BWA, samtools and haploid bcftools calling. A prespecified reference-callability gate determined whether public-data phylogenetics was justified. Nextflow orchestrated simulation, sequence processing and synthetic maximum-likelihood phylogenetics; R supplied statistical summaries and figures. The study demonstrates reproducibility and limitations of inference rather than clinical outbreak-detection accuracy.

## Introduction

Candida auris surveillance needs appropriate sequence analysis and careful integration of hospital epidemiology. Closely related isolates can share ancestry without a direct transmission event. This project therefore distinguishes a known-truth computational experiment from public fungal read processing. It is relevant to antifungal-resistance and healthcare-associated infection research, but does not infer resistance phenotypes, identify occupational infections or reconstruct a real hospital outbreak.

## Methods

### Synthetic ancestry and observation design

Each population contains 80 synthetic people, four ward categories and eight binary founder sequences across 600 variable sites. The first eight people and additional introductions with probability 0.12 seed new roots. Other people choose a parent from earlier generated people, inherit its genome and receive Poisson(2) binary substitutions. They share the parent's ward with probability 0.9; otherwise a ward is drawn uniformly. Parent-child sampling-date increments are uniform integers 1–8 days. Introductions receive dates 0–80. Admission and discharge are set at five days before and fifteen days after the generated date.

These assumptions are illustrative, not fitted C. auris epidemiology. Genomes contain no inferred fungal mutation hotspots, resistance loci, recombination or empirically calibrated evolution rate. Parent links are assumed transmission truth for evaluating candidate rules. Shared introduction ancestry does not make every within-root pair a direct transmission event.

The sequence fixture embeds the 600 binary states at fixed positions in an otherwise random 6-kb ancestor. It is explicitly nonbiological and does not represent a complete fungal genome. Both maximum-likelihood and neighbour-joining trees describe these fixtures, not observed fungal clades.

For individuals i and j, synthetic Hamming distance is

$$d_{ij}=\sum_{k=1}^{600}\mathbf1(G_{ik}\ne G_{jk}).$$

The genomic rule calls a candidate pair when both are sampled, pass the synthetic quality gate and have observed distance at most a cutoff. Cutoffs 2, 5 and 10 are prespecified, with 5 as the primary illustrative comparison. The integrated rule additionally requires observed matching wards, overlapping admissions and sampling dates within 30 days. These are not validated clinical thresholds.

Four paired scenarios use the same underlying population and random numbers: complete observations; 60% independent person sampling; 25% independent ward missingness; and poor sequence quality, which excludes approximately 25% of people and adds twice a Poisson(1) count to pair distances. This observation model approximates loss of reliable sequence and erroneous distances. It does not model raw-base errors or calculate actual synthetic read depth.

For true parent edges E and called pairs C,

$$TP=|E\cap C|,\quad FP=|C\setminus E|,\quad FN=|E\setminus C|.$$

$$\mathrm{Precision}=\frac{TP}{TP+FP},\qquad\mathrm{Sensitivity}=\frac{TP}{TP+FN}.$$

Unsampled or failed-quality true edges remain in the population-sensitivity denominator. Precision is undefined when no links are called; valid-replicate counts are retained. Relatives and pairs are dependent, so uncertainty is computed across independent population replicates, not individual pairs:

$$\bar\theta\ \pm\ t_{0.975,R-1}s_\theta/\sqrt R,\qquad R=100.$$

These are Monte Carlo intervals for the simulated average, not clinical confidence intervals. Paired method differences are exported separately. The script checks true-edge accounting, metric ranges and symmetric distances.

### Synthetic phylogenetics

IQ-TREE fits GTR+G to the full 6-kb alignment, including invariant sites, with 1,000 ultrafast bootstrap replicates, two threads and a fixed seed. Including invariant positions avoids SNP-only ascertainment treatment. R ape constructs a neighbour-joining comparator from complete synthetic distances. Display roots and branch support do not identify transmission direction or validate a direct link.

### Public fungal read execution check

Four reduced read pairs, labelled SRR13710812, SRR14802833, SRR14802854 and SRR14802877, and the supplied c_auris_test.fasta reference are downloaded from CDCgov/mycosnp commit 916e431aa9888d93a4e0a3e55a57bfe74c310866. Source URLs, byte sizes and SHA256 checksums are retained. These files are upstream demonstration subsets, not complete SRA runs. No clinical metadata or resistance labels are inferred from their identifiers.

fastp performs paired-read QC, BWA aligns to the supplied reference and samtools sorts, indexes and summarises coverage. bcftools uses haploid calls with mapping quality at least 30, base quality at least 20, call QUAL at least 20 and depth at least five. Coverage summaries and a depth-five callability fraction are exported. The prespecified public-tree gate requires at least 90% of reference positions with depth at least five for each included sample. Mapping-derived callability is not species confirmation, comprehensive fungal QC, diagnostic sensitivity or proof of a negative result.

This compact exercise is not a complete MycoSNP execution. It does not implement duplicate masking, clade-specific reference selection, complex repeat handling, mixed-infection assessment or antifungal-resistance interpretation. Subsampled reads cannot support conclusions about the original full sequencing runs.

## Results

All 100 populations completed, producing 2,400 scenario-threshold-method records. The primary-cutoff results show how requiring epidemiological agreement changes precision and recovery of planted direct edges. Missing ward information makes that agreement unavailable for some true edges. Other relatives can remain genomically close without being parent-child pairs.

SIMULATION_TABLE

![Candidate-link performance and Monte Carlo uncertainty](results/simulation/candidate_link_accuracy.png)

Different cutoffs change the balance between missed edges and false candidate links. The full grid is retained, with no truth-driven optimisation of a single cutoff.

![Sensitivity to illustrative distance cutoffs](results/simulation/threshold_sensitivity.png)

The maximum-likelihood tree below comes from synthetic observed sequence fixtures. Its circular topology is displayed without proportional branch lengths for readability; the full branch-length Newick is retained. Node labels show bootstrap support of at least 95. Support measures genetic split stability under the fitted model; it cannot distinguish direct transmission from common ancestry.

![Maximum-likelihood tree of synthetic sequences](results/simulation/synthetic_ml_phylogeny.png)

### Public read callability

PUBLIC_TABLE

PUBLIC_INTERPRETATION

![Reference callability in the reduced public fungal reads](results/public_summary/public_read_callability.png)

## Discussion

The simulations demonstrate why genomic and epidemiological evidence answer related but distinct questions. Apparent precision gains depend on deliberately generated ancestry and hospital metadata; requiring metadata can also remove true links. The public exercise adds hands-on fungal read QC, mapping and haploid calling, while the callability gate prevents an unsupported public phylogeny. Neither branch estimates transmission accuracy in real patients.

Limitations include simple nonbiological genomes, arbitrary branch mutation counts and cutoffs, uncalibrated admission windows, random rather than contact-constrained parents, and an approximate poor-quality model. Patient, environmental and staff sampling are not jointly modelled. There are no antifungal susceptibility measurements or resistance-mutation analyses. The design must not be represented as a validated C. auris transmission pipeline or direct occupational-exposure study.

## Conclusion

The project provides an auditable simulation benchmark and a separate public fungal read-processing check. Real surveillance requires complete appropriately selected reads, clade-aware references, organism-specific QC, reliable epidemiological metadata and independent evaluation. The implementation and its limits are documented together.

## Reproducibility

`nextflow run main.nf` runs 100 simulation replicates and synthetic maximum-likelihood phylogenetics. `-profile smoke --outdir results-smoke` uses two replicates. `python3 scripts/fetch_public.py` downloads the pinned demonstration inputs; `nextflow run public_reads.nf` processes them separately. The supplied environment file describes Linux dependencies. Local Toshiba commands, report generation and resource paths are recorded in `RUN_WORKFLOW.txt`. References and reads remain in the ignored cache. Compact results, input checksums, scripts and figures are versioned.

## References

- CDC MycoSNP demonstration resources: https://github.com/CDCgov/mycosnp/tree/916e431aa9888d93a4e0a3e55a57bfe74c310866/demo
- CDC MycoSNP Nextflow workflow: https://github.com/CDCgov/mycosnp-nf
- Rhodes et al. Genomic epidemiology of the UK outbreak of the emerging human fungal pathogen Candida auris (2018). https://doi.org/10.1038/s41426-018-0045-x
- Clade distribution of Candida auris in South Africa using whole genome sequencing of clinical and environmental isolates (2021). https://doi.org/10.1080/22221751.2021.1944323
'''
text=text.replace('SIMULATION_TABLE',table(['Scenario','Rule','Precision','Population sensitivity','Replicates'],rows)).replace('PUBLIC_TABLE',pubtable)
interp=f'{passing} of four reduced demonstration samples passed the 90% callability gate. '
interp+=('No public-data phylogenetic tree is inferred from these low-coverage subsets. This is a quality-gate result, not an assessment of the complete original SRA data or organism absence.' if passing<3 else 'Passing coverage alone does not establish species identity, correct clade reference or outbreak membership; no public transmission claim is made.')
text=text.replace('PUBLIC_INTERPRETATION',interp)
(root/'README.md').write_text(text,encoding='utf-8')
report=root/'report';report.mkdir(exist_ok=True)
qmd=text.replace('# Candida auris surveillance with synthetic outbreak benchmarks and public read QC\n\n**Vusumuzi Mabasa**\n','').replace('](results/','](../results/')
(report/'Candida_Auris_Report.qmd').write_text('---\ntitle: "Simulation and public read QC for Candida auris surveillance"\nauthor: "Vusumuzi Mabasa"\nformat:\n  docx:\n    toc: false\n---\n\n'+qmd,encoding='utf-8')
print('Built research README and matching Quarto manuscript')
