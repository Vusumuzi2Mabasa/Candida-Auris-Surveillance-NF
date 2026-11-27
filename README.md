# Ward and temporal patterns in simulated Candida auris surveillance

**Vusumuzi Mabasa | 27 November 2026**

**Entirely synthetic outbreak pattern analysis with a separate public read QC component**

[Word report](report/Candida_Auris_Report.docx) | [PDF report](report/Candida_Auris_Report.pdf) | [R analysis](epidemiology/analysis.R) | [Original analyses and manuscript](archive/pre-epidemiology-refocus/README.md)

## Abstract

**Background.** An outbreak investigation asks where and when sampled isolates occur and whether genetic relatedness aligns with ward and temporal information. **Aim.** To describe these patterns in a fixed synthetic Candida auris surveillance example. **Methods.** We reanalysed the saved 80-record population, constructed ward-specific epidemic curves and admission timelines, and described genetic distances and candidate components. Parent and introduction labels were excluded from epidemiological inference. Reduced public CDC demonstration reads remained a separate sequencing QC component.

**Results.** Eighty isolate records occupied three of the four possible ward categories; ward 4 had no sampled records. Of 3160 possible isolate pairs, 199 met the illustrative genetic cutoff and 132 also met ward and temporal compatibility. These formed 12 components containing multiple records. **Conclusion.** Joint ward, time and genetic descriptions narrow the interpretation of related isolates but do not establish acquisition rates or direct transmission.

## Introduction

Genomic surveillance can identify related isolates, but epidemiological interpretation requires information about when and where people received care. The substantive question here is how the ward and time distribution of sampled records relates to genomic similarity. The previous candidate-link accuracy experiments are retained as supplementary methods work rather than the primary study outcome.

### Aim and objectives

The aim was to describe ward-associated and temporal patterns of synthetic isolate sampling and candidate genomic groupings. Objectives were to characterise records by ward and sampling day; display constructed admission overlap; describe genetic distances within and between wards; and identify candidate components under an explicit, illustrative ward-time-genetic definition.

## Methods

### Design and records

This is a descriptive investigation of the first saved synthetic population from the existing generator, with 80 people and one isolate record per person. No people, genomes, dates or outcomes were regenerated. Identifier uniqueness, complete metadata, ordered admission/sample/discharge times and a symmetric zero-diagonal distance matrix were verified. Ward labels and sampling days are synthetic. The existing generator shares a parent's ward with probability 0.9 and produces descendants at later sampling days; therefore temporal and ward clustering partly reflect imposed assumptions.

All records are sampled synthetic people, without a distinction between colonisation and clinical infection. There are no uninfected comparison patients, prospectively observed acquisition endpoints, ward census denominators or validated onset dates. Consequently we estimate neither incidence nor patient-level infection risks. Admission and discharge were constructed as sample day minus five and plus fifteen; they are not measured lengths of hospital stay. Only one ward is recorded per person, so patient movements cannot be reconstructed.

### Genetic and epidemiological descriptions

Complete synthetic genetic distances count differences across 600 binary variable sites. Genetically close pairs had distance at most five. The fixed illustrative cutoff was inherited from the existing experiment and was not tuned using epidemiological results or latent parent labels. Epidemiological compatibility required the same ward, overlapping constructed stays and samples at most 30 days apart:

$$C_{ij}=I(d_{ij}\le5)I(w_i=w_j)I(a_i\le b_j)I(a_j\le b_i)I(|t_i-t_j|\le30).$$

Here a and b are admission and discharge days. Components are connected sets of compatible pairs. Single-linkage chaining means that not every pair within a component necessarily satisfies the rule. Components are candidate groups, not proven transmission clusters. Latent parent/root labels are neither predictors nor an observed clinical gold standard in this analysis.

Ward counts and weekly sampling distributions describe the fixed records. Median and interquartile genetic distances are descriptive. Pairs share individuals and are not independent; no conventional pairwise significance tests or binomial confidence intervals were applied. With no infection-free cohort, fitting a risk-factor regression would answer an unsupported question.

An existing maximum-likelihood tree of nonbiological sequence fixtures supplies a genetic display. Forty identifiers S1 through S40 were fixed for display readability; all 80 records enter the descriptive and candidate analyses. The full 80-tip tree remains available. Ward colours do not identify real fungal clades or direction of transmission. No molecular clock, antifungal-resistance locus or empirically calibrated fungal mutation process is assumed.

### Separate public read component

Four reduced CDC MycoSNP demonstration read pairs underwent the previously completed fastp, BWA, samtools and haploid bcftools workflow. They did not meet the reference-callability requirement for a defensible public-data phylogeny. These data are retained as a QC example, not combined with the synthetic population and not presented as observed hospital epidemiology.

## Results

### Ward and temporal distributions

The ward table defines the sampling distribution and retains the empty fourth ward category. No records were sampled in ward 4. Different ward counts describe this generated sample, without establishing different infection risks among all admitted patients.

**Table 1 Ward distribution and sampling times of synthetic isolate records**

| Ward | N | Percent | Median sample day | First sample day | Last sample day |
| --- | --- | --- | --- | --- | --- |
| Ward 1 | 2 | 2.5 | 53 | 50 | 56 |
| Ward 2 | 36 | 45 | 32 | 9 | 87 |
| Ward 3 | 42 | 52.5 | 45 | 2 | 84 |
| Ward 4 | 0 | 0 |  |  |  |

The epidemic curves show where sampling events accumulate over relative simulation days. Descendant sampling dates are generated after their parent dates, so concentrations over time are expected under the model. They should not be read as an observed epidemic in any hospital.

![Figure 1 Ward specific sampling curves in the synthetic surveillance population](epidemiology/figures/epidemic_curve.png)

Constructed stays reveal which records could overlap in the same ward. Because every stay is imposed around its sample date, overlap describes the fixture design rather than independently measured patient contact.

![Figure 2 Sampling dates and constructed ward admission windows](epidemiology/figures/ward_timeline.png)

### Candidate groupings and genomic relatedness

Genetic proximity and ward-time compatibility describe different restrictions on the same records. The table reports the number of pairs satisfying each restriction. Counts overlap and should not be summed as mutually exclusive categories.

**Table 2 Descriptive pair counts under the stated candidate link definition**

| Description | Pairs |
| --- | --- |
| All isolate pairs | 3160 |
| Same recorded ward | 1492 |
| Overlapping constructed stays | 1695 |
| Genetically close at illustrative cutoff | 199 |
| Ward and time compatible | 846 |
| Genetically close and ward time compatible | 132 |

Adding ward and temporal compatibility reduces the set of genetically close candidate pairs. This is a descriptive narrowing of possible links, not an estimate of sensitivity, specificity or the number of true transmissions.

![Figure 3 Candidate pair counts under the fixed compatibility rule](epidemiology/figures/candidate_links.png)

**Table 3 Connected components containing at least two records**

| Component | Ward | Records |
| --- | --- | --- |
| C5 | Ward 1 | 2 |
| C6 | Ward 2 | 11 |
| C2 | Ward 2 | 10 |
| C11 | Ward 2 | 6 |
| C4 | Ward 2 | 2 |
| C7 | Ward 3 | 13 |
| C3 | Ward 3 | 8 |
| C1 | Ward 3 | 6 |
| C8 | Ward 3 | 5 |
| C17 | Ward 3 | 3 |
| C10 | Ward 3 | 2 |
| C15 | Ward 3 | 2 |

The genetic-distance summaries describe the distributions within and across recorded wards. The tree provides a complementary view of genetic similarity, with ward labels supplying epidemiological context. Similar tips may share ancestry without direct contact; matching ward colours do not establish the location of acquisition.

**Table 4 Synthetic genetic distances by recorded ward agreement**

| Comparison | Pairs | Median | Lower_quartile | Upper_quartile |
| --- | --- | --- | --- | --- |
| Same ward pairs | 1492 | 150 | 13 | 162.25 |
| Different ward pairs | 1668 | 152 | 147.75 | 165 |

![Figure 4 Prespecified 40 tip display from the existing synthetic maximum likelihood tree](epidemiology/figures/synthetic_phylogeny.png)

## Discussion

This investigation centres on the ward and temporal pattern of sampled records and the interpretation of genetic groupings. It demonstrates how a descriptive outbreak analysis can report a defined population, epidemic curves, ward overlap and genomic context without requiring a comparison of algorithms. Its candidate components are operational groupings whose interpretation remains conditional on the cutoff and available metadata.

The main constraints are the absence of nonsampled or infection-free patients, constructed stays, one ward per record, and an ancestry model deliberately producing ward and time clustering. The binary genetic fixture is not a real fungal genome. These limitations prevent incidence estimation, risk-factor regression, clinical antifungal inference and reconstruction of direct transmission. The small public read subsets cannot fill those gaps. Missing metadata and incomplete ascertainment remain important practical concerns; their previously recorded benchmarks are preserved as supporting sensitivity work.

## Conclusion

The synthetic surveillance records support descriptive epidemiological questions about ward, sampling time and candidate relatedness. They do not support clinical acquisition rates or patient-level causal claims. The report therefore presents distributions, timelines and genomic context as its primary findings.

## Supplementary public read QC and original benchmarks

The public read QC table records why those reduced inputs do not justify a public phylogeny. The original repeated simulations, candidate-link accuracy summaries and sequencing audit remain unchanged and are documented in the archived manuscript.

**Table S1 Preserved QC for reduced public demonstration reads**

| sample | positions | depth5_sites | callable_fraction | phylogeny_eligible |
| --- | --- | --- | --- | --- |
| SRR13710812 | 12365959 | 1836 | 0.000148472 | 0 |
| SRR14802833 | 12365959 | 12962 | 0.0010482 | 0 |
| SRR14802854 | 12365959 | 28018 | 0.00226574 | 0 |
| SRR14802877 | 12365959 | 23360 | 0.00188906 | 0 |

## Reproducibility

Run `Rscript --vanilla epidemiology/analysis.R --report` from the root with the recorded R packages and Quarto installed. This reuses saved metadata, distances and tree outputs, generates descriptive tables and figures, verifies original hashes and renders the Word report. Existing Nextflow workflows remain available through `main.nf` and `public_reads.nf`; the original execution protocol is retained in `RUN_WORKFLOW.txt`.

The analysis has no NICD or CDC affiliation or endorsement. Public source provenance and the original tool/database versions remain recorded with the sequencing outputs. No new sequencing tools, reference downloads or clinical thresholds were introduced for this refocus.

## References

1. NICD Centre for Healthcare Associated Infections Antimicrobial Resistance and Mycoses. [Surveillance context](https://www.nicd.ac.za/centres/centre-for-healthcare-associated-infections-antimicrobial-resistance-and-mycoses/).
2. CDC MycoSNP. [Public workflow and demonstration resources](https://github.com/CDCgov/mycosnp-nf).

