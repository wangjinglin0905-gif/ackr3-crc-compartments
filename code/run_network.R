library(scTenifoldNet);library(scTenifoldKnk);library(Matrix)
RhpcBLASctl::blas_set_num_threads(2);RhpcBLASctl::omp_set_num_threads(2)
args<-commandArgs(TRUE);O<-enc2utf8(args[1]);stopifnot(dir.exists(O))
dir.create(file.path(O,'qa'),showWarnings=FALSE)
g<-readLines(file.path(O,'cache/network_genes.txt'));dir.create(file.path(O,'results/network'),showWarnings=FALSE)
seeds<-c(20261112,20261113,20261114);statsout<-list();statsfile<-file.path(O,'results/network/run_diagnostics.csv')
perturb<-function(wt,gene,seed){
 ko<-wt;ko[gene,]<-0;set.seed(seed)
 ma<-manifoldAlignment(wt,ko,d=2,nCores=2)
 dr<-scTenifoldKnk:::dRegulation(ma,gKO=gene,empiricalNull=FALSE)
 stopifnot(all(is.finite(dr$distance)))
 dr
}
for(lab in c('SMC','Pelka')){
 a<-read.csv(file.path(O,paste0('cache/',lab,'_network_meta.csv')))
 xx<-as(readMM(file.path(O,paste0('cache/',lab,'_network_fullCPM.mtx'))),'CsparseMatrix');rownames(xx)<-g
 variants<-c('primary','seed2','seed3',paste0('leave_',sort(unique(a$donor))),'logCPM','depth_subtype_residual')
 for(v in variants){
  key<-paste(lab,v,sep='_');dest<-file.path(O,'results/network',paste0(key,'.csv'));if(file.exists(dest))next
  seed<-if(v=='seed2')seeds[2] else if(v=='seed3')seeds[3] else seeds[1]
  av<-a;ix<-seq_len(nrow(a));if(startsWith(v,'leave_'))ix<-ix[a$donor!=sub('leave_','',v)]
  set.seed(seed);cols<-unlist(lapply(split(ix,a$donor[ix]),function(i)sample(i,min(100,length(i)))))
  x<-as.matrix(xx[,cols]);am<-a[cols,];rownames(am)<-NULL
  if(v %in% c('logCPM','depth_subtype_residual'))x<-log1p(x)
  if(v=='depth_subtype_residual'){
   am$logdepth<-log1p(am$depth);am$subtype<-factor(am$subtype)
   design<-if(nlevels(am$subtype)>1)model.matrix(~logdepth+subtype,am) else model.matrix(~logdepth,am)
   x<-t(qr.resid(qr(design),t(x)));rownames(x)<-g
  }
  constant<-apply(x,1,sd)<1e-10;stopifnot(!constant[g=='ACKR3']);x<-x[!constant,,drop=FALSE]
  tm<-proc.time()[3];set.seed(seed)
  nets<-makeNetworks(x,nNet=10,nCells=300,nComp=3,q=.9,nCores=2)
  td<-tensorDecomposition(nets,K=3,maxIter=1000,maxError=1e-5,nDecimal=3,seed=seed)
  wt<-t(as.matrix(scTenifoldKnk:::strictDirection(td$X,lambda=0)));diag(wt)<-0
  saveRDS(wt,file.path(O,'cache',paste0(key,'_WT.rds')))
  outdeg<-sum(wt['ACKR3',]!=0)
  if(outdeg==0)stop(paste(key,'ACKR3 has zero outgoing edges: no biological KO interpretation'))
  dr<-perturb(wt,'ACKR3',seed);write.csv(dr,dest,row.names=FALSE)
  write.csv(am[,c('cell','donor','subtype','depth','ACKR3')],file.path(O,'results/network',paste0(key,'_cells.csv')),row.names=FALSE)
  statsout[[length(statsout)+1]]<-data.frame(cohort=lab,variant=v,seed=seed,genes=nrow(x),cells=ncol(x),donors=length(unique(am$donor)),target_outdegree=outdeg,seconds=proc.time()[3]-tm,algorithm_FDR_hits=sum(dr$p.adj<.05,na.rm=TRUE))
  write.csv(do.call(rbind,statsout),statsfile,row.names=FALSE)
  if(v=='primary'){
   # Select controls using input expression/detection and WT degree, never KO response.
   feat<-read.csv(file.path(O,paste0('results/',lab,'_feature_eligibility.csv')))
   f<-feat[match(rownames(wt),feat$gene),];f$degree<-rowSums(wt!=0)
   z<-scale(cbind(log1p(f$logCPM_mean),qlogis(pmax(.001,pmin(.999,f$detected))),log1p(f$degree)))
   d<-rowSums((z-matrix(z[which(f$gene=='ACKR3'),],nrow(z),ncol(z),byrow=TRUE))^2)
   controls<-f$gene[order(d)][f$gene[order(d)]!='ACKR3'][1:10]
   f$matching_distance<-d;f$is_control<-f$gene%in%controls
   write.csv(f,file.path(O,'results/network',paste0(lab,'_control_matching.csv')),row.names=FALSE)
   for(cg in controls){cd<-perturb(wt,cg,seed);write.csv(cd,file.path(O,'results/network',paste0(lab,'_control_',cg,'.csv')),row.names=FALSE)}
   set.seed(seed);nullma<-manifoldAlignment(wt,wt,d=2,nCores=2)
   # Raw paired embedding distances for identical-network numerical null.
   nullmat<-as.matrix(nullma);saveRDS(nullmat,file.path(O,'cache',paste0(lab,'_identical_network_alignment.rds')))
  }
  cat('COMPLETED',key,'seconds',proc.time()[3]-tm,'\n');flush.console()
 }
}
writeLines(capture.output(sessionInfo()),file.path(O,'qa/R_session.txt'))
