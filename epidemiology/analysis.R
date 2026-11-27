source(file.path(dirname(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1])),'helpers.R'),encoding='UTF-8')
m<-read.csv('results/simulation/example_synthetic_metadata.csv');distance<-as.matrix(read.csv('results/simulation/example_synthetic_distances.csv',check.names=FALSE));stopifnot(identical(colnames(distance),m$id));rownames(distance)<-m$id
stopifnot(nrow(m)==80,!anyDuplicated(m$id),identical(rownames(distance),m$id),all(distance==t(distance)),all(diag(distance)==0),!anyNA(m),all(m$admit<=m$date),all(m$date<=m$discharge))
checks$records<-80;checks$latent_parent_labels_used_for_inference<-FALSE;checks$clinical_incidence_estimated<-FALSE
analysis<-m[c('id','ward','date','admit','discharge')];write.csv(analysis,file.path(ep,'isolate_metadata.csv'),row.names=FALSE)
ward<-do.call(rbind,lapply(1:4,function(w){z<-m[m$ward==w,];data.frame(Ward=paste('Ward',w),N=nrow(z),Percent=round(100*nrow(z)/nrow(m),1),`Median sample day`=if(nrow(z))median(z$date) else NA_real_,`First sample day`=if(nrow(z))min(z$date) else NA_real_,`Last sample day`=if(nrow(z))max(z$date) else NA_real_,check.names=FALSE)}))
save_table('ward',ward,'Table 1 Ward distribution and sampling times of synthetic isolate records')
pair<-which(upper.tri(distance),arr.ind=TRUE);i<-pair[,1];j<-pair[,2]
overlap<-m$admit[i]<=m$discharge[j]&m$admit[j]<=m$discharge[i]
same<-m$ward[i]==m$ward[j];close<-distance[pair]<=5;compatible<-same&overlap&abs(m$date[i]-m$date[j])<=30
links<-pair[close&compatible,,drop=FALSE];membership<-seq_len(nrow(m))
if(nrow(links))for(k in seq_len(nrow(links))){a<-membership[links[k,1]];b<-membership[links[k,2]];membership[membership==b]<-a}
sizes<-table(membership);analysis$component<-ifelse(sizes[as.character(membership)]>1,paste0('C',match(membership,unique(membership))),'Singleton')
write.csv(analysis,file.path(ep,'candidate_components.csv'),row.names=FALSE)
pair_summary<-data.frame(Description=c('All isolate pairs','Same recorded ward','Overlapping constructed stays','Genetically close at illustrative cutoff','Ward and time compatible','Genetically close and ward time compatible'),Pairs=c(nrow(pair),sum(same),sum(overlap),sum(close),sum(compatible),sum(close&compatible)))
save_table('pairs',pair_summary,'Table 2 Descriptive pair counts under the stated candidate link definition')
cluster<-aggregate(id~component+ward,analysis,function(x)length(x));names(cluster)[3]<-'N';cluster<-cluster[cluster$component!='Singleton',];cluster<-cluster[order(cluster$ward,-cluster$N),]
save_table('components',data.frame(Component=cluster$component,Ward=paste('Ward',cluster$ward),Records=cluster$N),'Table 3 Connected components containing at least two records')
same_d<-distance[pair][same];different_d<-distance[pair][!same]
ds<-data.frame(Comparison=c('Same ward pairs','Different ward pairs'),Pairs=c(length(same_d),length(different_d)),Median=c(median(same_d),median(different_d)),Lower_quartile=c(quantile(same_d,.25),quantile(different_d,.25)),Upper_quartile=c(quantile(same_d,.75),quantile(different_d,.75)))
save_table('distances',ds,'Table 4 Synthetic genetic distances by recorded ward agreement')
week<-floor(m$date/7);curves<-as.data.frame(table(week=factor(week,levels=seq(0,max(week))),ward=factor(m$ward,levels=1:4)));curves$start_day<-as.integer(as.character(curves$week))*7;curves$ward<-paste('Ward',curves$ward)
f1<-save_plot('epidemic_curve',ggplot(curves,aes(start_day,Freq))+geom_col(fill='#167D9A',width=6)+facet_wrap(~ward,ncol=2)+labs(x='Day at start of seven day sampling interval',y='Sampled synthetic isolate records',title='Temporal distribution of sampled isolates by ward',subtitle='Relative simulation days; no population at risk denominator'),8,5)
timeline<-m;timeline$ward<-paste('Ward',timeline$ward);timeline$id<-factor(timeline$id,levels=timeline$id[order(timeline$ward,timeline$date)])
f2<-save_plot('ward_timeline',ggplot(timeline,aes(y=id,x=admit,xend=discharge,yend=id))+geom_segment(colour='grey65',linewidth=.5)+geom_point(aes(x=date),colour='#167D9A',size=1)+facet_grid(ward~.,scales='free_y',space='free_y',switch='y')+labs(x='Relative simulation day',y='Synthetic isolate record',title='Recorded sampling and constructed admission windows',subtitle='Grey segments: imposed stays; points: sample dates')+theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(),strip.text.y.left=element_text(angle=0,size=9),strip.placement='outside'),8,6)
z<-data.frame(Group=c('Genetically close pairs','Genetically close and ward time compatible'),Pairs=c(sum(close),sum(close&compatible)))
f3<-save_plot('candidate_links',ggplot(z,aes(Group,Pairs))+geom_col(fill='#167D9A',width=.55)+geom_text(aes(label=Pairs),vjust=-.4)+labs(x=NULL,y='Candidate isolate pairs',title='Epidemiological compatibility of genetically close isolates',subtitle='Descriptive counts; shared isolates make pairs dependent')+coord_flip(),8,3.6)
tree<-ape::read.tree('results/phylogeny/synthetic_ml.treefile');shown<-paste0('S',1:40);stopifnot(all(shown %in% tree$tip.label));small<-ape::ladderize(ape::keep.tip(tree,shown))
png(file.path(figdir,'synthetic_phylogeny.png'),width=2100,height=1900,res=300);par(mar=c(3,1,4,8),xpd=NA)
cols<-c('#167D9A','#B56528','#667C54','#80558C')[m$ward[match(small$tip.label,m$id)]]
ape::plot.phylo(small,cex=.6,tip.color=cols,main='Synthetic genomic relatedness with ward labels',show.node.label=FALSE);ape::add.scale.bar(cex=.7);legend('topright',legend=paste('Ward',1:4),col=c('#167D9A','#B56528','#667C54','#80558C'),pch=16,cex=.7,bty='n');dev.off()
pub<-read.csv('results/public_summary/public_read_callability.csv');save_table('public_qc',pub,'Table S1 Preserved QC for reduced public demonstration reads')
checks$pair_count<-nrow(pair);checks$candidate_links<-sum(close&compatible);checks$components_with_multiple_records<-nrow(cluster);checks$all_80_records_retained<-TRUE;checks$possible_ward_categories<-4;checks$occupied_wards<-length(unique(m$ward))
body<-paste0(r"(## Abstract

**Background.** An outbreak investigation asks where and when sampled isolates occur and whether genetic relatedness aligns with ward and temporal information. **Aim.** To describe these patterns in a fixed synthetic Candida auris surveillance example. **Methods.** We reanalysed the saved 80-record population, constructed ward-specific epidemic curves and admission timelines, and described genetic distances and candidate components. Parent and introduction labels were excluded from epidemiological inference. Reduced public CDC demonstration reads remained a separate sequencing QC component.

)",sprintf('**Results.** Eighty isolate records occupied three of the four possible ward categories; ward 4 had no sampled records. Of %d possible isolate pairs, %d met the illustrative genetic cutoff and %d also met ward and temporal compatibility. These formed %d components containing multiple records. **Conclusion.** Joint ward, time and genetic descriptions narrow the interpretation of related isolates but do not establish acquisition rates or direct transmission.\n\n',nrow(pair),sum(close),sum(close&compatible),nrow(cluster)),r"(## Introduction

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

)",T('ward'),r"(

The epidemic curves show where sampling events accumulate over relative simulation days. Descendant sampling dates are generated after their parent dates, so concentrations over time are expected under the model. They should not be read as an observed epidemic in any hospital.

)",F(f1,'Figure 1 Ward specific sampling curves in the synthetic surveillance population'),r"(

Constructed stays reveal which records could overlap in the same ward. Because every stay is imposed around its sample date, overlap describes the fixture design rather than independently measured patient contact.

)",F(f2,'Figure 2 Sampling dates and constructed ward admission windows'),r"(

### Candidate groupings and genomic relatedness

Genetic proximity and ward-time compatibility describe different restrictions on the same records. The table reports the number of pairs satisfying each restriction. Counts overlap and should not be summed as mutually exclusive categories.

)",T('pairs'),r"(

Adding ward and temporal compatibility reduces the set of genetically close candidate pairs. This is a descriptive narrowing of possible links, not an estimate of sensitivity, specificity or the number of true transmissions.

)",F(f3,'Figure 3 Candidate pair counts under the fixed compatibility rule'),'\n\n',T('components'),r"(

The genetic-distance summaries describe the distributions within and across recorded wards. The tree provides a complementary view of genetic similarity, with ward labels supplying epidemiological context. Similar tips may share ancestry without direct contact; matching ward colours do not establish the location of acquisition.

)",T('distances'),'\n\n',F('epidemiology/figures/synthetic_phylogeny.png','Figure 4 Prespecified 40 tip display from the existing synthetic maximum likelihood tree'),r"(

## Discussion

This investigation centres on the ward and temporal pattern of sampled records and the interpretation of genetic groupings. It demonstrates how a descriptive outbreak analysis can report a defined population, epidemic curves, ward overlap and genomic context without requiring a comparison of algorithms. Its candidate components are operational groupings whose interpretation remains conditional on the cutoff and available metadata.

The main constraints are the absence of nonsampled or infection-free patients, constructed stays, one ward per record, and an ancestry model deliberately producing ward and time clustering. The binary genetic fixture is not a real fungal genome. These limitations prevent incidence estimation, risk-factor regression, clinical antifungal inference and reconstruction of direct transmission. The small public read subsets cannot fill those gaps. Missing metadata and incomplete ascertainment remain important practical concerns; their previously recorded benchmarks are preserved as supporting sensitivity work.

## Conclusion

The synthetic surveillance records support descriptive epidemiological questions about ward, sampling time and candidate relatedness. They do not support clinical acquisition rates or patient-level causal claims. The report therefore presents distributions, timelines and genomic context as its primary findings.

## Supplementary public read QC and original benchmarks

The public read QC table records why those reduced inputs do not justify a public phylogeny. The original repeated simulations, candidate-link accuracy summaries and sequencing audit remain unchanged and are documented in the archived manuscript.

)",T('public_qc'),r"(

## Reproducibility

Run `Rscript --vanilla epidemiology/analysis.R --report` from the root with the recorded R packages and Quarto installed. This reuses saved metadata, distances and tree outputs, generates descriptive tables and figures, verifies original hashes and renders the Word report. Existing Nextflow workflows remain available through `main.nf` and `public_reads.nf`; the original execution protocol is retained in `RUN_WORKFLOW.txt`.

The analysis has no NICD or CDC affiliation or endorsement. Public source provenance and the original tool/database versions remain recorded with the sequencing outputs. No new sequencing tools, reference downloads or clinical thresholds were introduced for this refocus.

## References

1. NICD Centre for Healthcare Associated Infections Antimicrobial Resistance and Mycoses. [Surveillance context](https://www.nicd.ac.za/centres/centre-for-healthcare-associated-infections-antimicrobial-resistance-and-mycoses/).
2. CDC MycoSNP. [Public workflow and demonstration resources](https://github.com/CDCgov/mycosnp-nf).
)")
write_study('Ward and temporal patterns in simulated Candida auris surveillance','Entirely synthetic outbreak pattern analysis with a separate public read QC component',body,'Candida_Auris_Report')
