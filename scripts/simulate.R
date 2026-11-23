args<-commandArgs(TRUE);out<-args[1];reps<-as.integer(args[2]);dir.create(out,recursive=TRUE,showWarnings=FALSE)
stopifnot(reps>=2)
for(p in c('ggplot2','ape','jsonlite'))if(!requireNamespace(p,quietly=TRUE))stop('Missing ',p)
one<-function(seed){
 set.seed(seed);n<-80;sites<-600;parents<-integer(n);root<-integer(n);ward<-integer(n);date<-integer(n);g<-matrix(0,n,sites)
 founder<-matrix(rbinom(8*sites,1,.15),8,sites)
 for(i in 1:n){
  if(i<=8 || runif(1)<.12){parents[i]<-0;root[i]<-i;ward[i]<-sample(1:4,1);date[i]<-sample(0:80,1);g[i,]<-founder[sample(1:8,1),]}
  else {parents[i]<-sample(seq_len(i-1),1);j<-parents[i];root[i]<-root[j];ward[i]<-if(runif(1)<.9)ward[j] else sample(1:4,1);date[i]<-date[j]+sample(1:8,1);g[i,]<-g[j,]}
  changes<-sample(sites,min(sites,rpois(1,2)));if(length(changes))g[i,changes]<-1-g[i,changes]
 }
 meta<-data.frame(id=paste0('S',seq_len(n)),parent=parents,root,ward,date,admit=date-5,discharge=date+15)
 list(g=g,meta=meta)
}
records<-list();idx<-0
for(rep in seq_len(reps)){
 dat<-one(70000+rep);g<-dat$g;m<-dat$meta;n<-nrow(g);rownames(g)<-m$id;dist<-as.matrix(stats::dist(g,method='manhattan'));pairs<-which(upper.tri(dist),arr.ind=TRUE);a<-pairs[,1];b<-pairs[,2];truth<-m$parent[b]==a
 stopifnot(sum(truth)==sum(m$parent>0),all(diag(dist)==0),all(dist==t(dist)))
 # Paired scenarios share underlying ancestry and observation random numbers.
 set.seed(90000+rep);sample_u<-runif(n);ward_u<-runif(n);call_u<-runif(n);noise<-rpois(nrow(pairs),1)
 for(scenario in c('baseline','sparse_sampling','missing_wards','poor_sequence')){
  sampled<-if(scenario=='sparse_sampling')sample_u<.6 else rep(TRUE,n)
  wards<-m$ward;if(scenario=='missing_wards')wards[ward_u<.25]<-NA
  callable<-if(scenario=='poor_sequence')call_u>.25 else rep(TRUE,n)
  eligible<-sampled[a]&sampled[b]&callable[a]&callable[b]
  observed<-dist[cbind(a,b)]+if(scenario=='poor_sequence')noise*2 else 0
  overlap<-m$admit[a]<=m$discharge[b]&m$admit[b]<=m$discharge[a]
  agree<-!is.na(wards[a])&!is.na(wards[b])&wards[a]==wards[b]&overlap&abs(m$date[a]-m$date[b])<=30
  agree[is.na(agree)]<-FALSE
  for(threshold in c(2,5,10))for(method in c('genomic','genomic_metadata')){
   call<-eligible&observed<=threshold;if(method=='genomic_metadata')call<-call&agree
   tp<-sum(call&truth);fp<-sum(call&!truth);fn<-sum(!call&truth)
   idx<-idx+1;records[[idx]]<-data.frame(replicate=rep,scenario,threshold,method,true_edges=sum(truth),sampled_true_edges=sum(truth&sampled[a]&sampled[b]),tp,fp,fn,precision=if(tp+fp)tp/(tp+fp) else NA_real_,sensitivity=tp/(tp+fn),candidate_links=sum(call))
  }
 }
 if(rep==1){
  write.csv(m,file.path(out,'example_synthetic_metadata.csv'),row.names=FALSE);write.csv(dist,file.path(out,'example_synthetic_distances.csv'),row.names=FALSE)
  # Nonbiological 6-kb sequence fixtures: mutations are branch counts, not
  # estimates of a C. auris genome-wide mutation rate or real clade diversity.
  set.seed(777);ancestor<-sample(c('A','C','G','T'),6000,TRUE);positions<-sample(6000,ncol(g))
  fasta<-unlist(lapply(seq_len(n),function(i){s<-ancestor;s[positions[g[i,]==1]]<-c(A='C',C='G',G='T',T='A')[s[positions[g[i,]==1]]];c(paste0('>',m$id[i]),paste0(s,collapse=''))}))
  writeLines(fasta,file.path(out,'synthetic_alignment.fasta'))
  tree<-ape::nj(as.dist(dist));ape::write.tree(tree,file=file.path(out,'synthetic_nj.nwk'))
  png(file.path(out,'synthetic_phylogeny.png'),width=1800,height=1600,res=220);plot(tree,cex=.5,main='Synthetic genetic relatedness; not a transmission tree');dev.off()
 }
}
r<-do.call(rbind,records);stopifnot(nrow(r)==reps*4*3*2,all(r$sensitivity>=0&r$sensitivity<=1),all(r$tp+r$fn==r$true_edges))
write.csv(r,file.path(out,'replicate_metrics.csv'),row.names=FALSE)
summary<-do.call(rbind,lapply(split(r,interaction(r$scenario,r$threshold,r$method,drop=TRUE)),function(x){s<-x[1,c('scenario','threshold','method')];s$replicates<-nrow(x);for(v in c('precision','sensitivity')){valid<-x[[v]][is.finite(x[[v]])];se<-sd(valid)/sqrt(length(valid));s[[v]]<-mean(valid);s[[paste0(v,'_lower')]]<-mean(valid)-qt(.975,length(valid)-1)*se;s[[paste0(v,'_upper')]]<-mean(valid)+qt(.975,length(valid)-1)*se;s[[paste0(v,'_valid_n')]]<-length(valid)};s}))
write.csv(summary,file.path(out,'summary.csv'),row.names=FALSE)
paired<-merge(r[r$method=='genomic',],r[r$method=='genomic_metadata',],by=c('replicate','scenario','threshold'),suffixes=c('_genomic','_integrated'));paired$precision_difference<-paired$precision_integrated-paired$precision_genomic;paired$sensitivity_difference<-paired$sensitivity_integrated-paired$sensitivity_genomic;write.csv(paired,file.path(out,'paired_differences.csv'),row.names=FALSE)
library(ggplot2);theme_set(theme_bw(base_size=11))
long<-rbind(transform(summary,metric='Precision',estimate=precision,lower=precision_lower,upper=precision_upper),transform(summary,metric='Sensitivity',estimate=sensitivity,lower=sensitivity_lower,upper=sensitivity_upper))
p<-ggplot(subset(long,threshold==5),aes(scenario,estimate,color=method))+geom_point(position=position_dodge(.4))+geom_errorbar(aes(ymin=lower,ymax=upper),width=.2,position=position_dodge(.4))+facet_wrap(~metric)+coord_flip()+labs(x=NULL,y='Mean and 95% Monte Carlo interval',color='Candidate-link rule')
ggsave(file.path(out,'candidate_link_accuracy.png'),p,width=10,height=5,dpi=300)
p<-ggplot(long,aes(threshold,estimate,color=method))+geom_line()+geom_point()+facet_grid(metric~scenario)+labs(x='Illustrative synthetic SNP cutoff',y='Mean performance')
ggsave(file.path(out,'threshold_sensitivity.png'),p,width=11,height=6,dpi=300)
jsonlite::write_json(list(passed=TRUE,replicates=reps,records=nrow(r),synthetic_people=80,source='Entirely synthetic ancestry and metadata; public read QC is separate',clinical_threshold=FALSE),file.path(out,'validation.json'),pretty=TRUE,auto_unbox=TRUE)
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
