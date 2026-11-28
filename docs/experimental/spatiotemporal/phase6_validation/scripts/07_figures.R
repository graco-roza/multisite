source("docs/experimental/spatiotemporal/phase6_validation/scripts/common.R")
library(ggplot2)
library(scales)
theme_set(theme_minimal(base_size=11)+theme(panel.grid.minor=element_blank(),
  legend.position="bottom",plot.title.position="plot",plot.caption.position="plot",
  axis.title=element_text(face="bold"),strip.text=element_text(face="bold")))
arch <- c(M0="#146578",M1="#C3712F",M2_equal="#7254A2",M2_reliability="#487148",directional="#B14569")
proc <- c(expansion="#157A6D",contraction="#BB5232",redistribution="#7658A4",numerical="#946313")
dump <- function(p,name,w=8.5,h=5.5) {
  ggsave(file.path(phase,"figures",paste0(name,".pdf")),p,width=w,height=h,device=cairo_pdf)
  ggsave(file.path(phase,"figures",paste0(name,".png")),p,width=w,height=h,dpi=260,bg="white")
}
mean_ci <- function(x,group) {
  res <- aggregate(x,group,function(y) c(est=mean(y),lo=mean(y)-1.96*sd(y)/sqrt(length(y)),
                                        hi=mean(y)+1.96*sd(y)/sqrt(length(y))))
  cbind(res[-ncol(res)],as.data.frame(res[[ncol(res)]]))
}
I <- read6("main_importance")
S <- read6("main_scores")
base_rows <- is.na(I$sensitivity_label) | I$sensitivity_label==""
s <- subset(I,base_rows & experiment=="strength" & estimand=="signed" &
            process==scenario & predictor==driver & architecture%in%c("M0","M1","M2_reliability"))
s$first <- as.numeric(s$rank==1)
strength <- mean_ci(s$first,s[c("scenario","strength","architecture")])
skill <- aggregate(improvement~scenario+strength+architecture,s,mean)
write6(merge(strength,skill),"summary_strength")
dump(ggplot(strength,aes(strength,est,colour=architecture))+
  geom_hline(yintercept=1/3,linetype="dashed",colour="grey65")+
  geom_pointrange(aes(ymin=pmax(lo,0),ymax=pmin(hi,1)),position=position_dodge(width=.12),linewidth=.45)+
  geom_line(position=position_dodge(width=.12))+facet_wrap(~scenario)+
  scale_x_continuous(breaks=c(0,.5,1,2,4))+scale_y_continuous(labels=percent,limits=c(0,1))+
  scale_colour_manual(values=arch)+
  labs(x="Environmental coefficient multiplier",y="Focal predictor ranked first",
       colour="Architecture",title="Predictor recovery as environmental selectivity increases",
       caption="Event rates target 5% of the current risk set. Dashed line marks one of three predictors."),"01_signal_recovery")
b <- subset(I,base_rows & experiment=="budget" & estimand=="signed" & method=="temporal" &
    architecture%in%c("M0","M1","M2_reliability") &
    ((process=="expansion" & predictor=="E1") | (process%in%c("contraction","redistribution") & predictor=="E2")))
b$first <- as.numeric(b$rank==1)
bst <- mean_ci(b$first,b[c("budget","process","architecture")])
bsk <- aggregate(improvement~budget+process+architecture,b,mean)
write6(merge(bst,bsk),"summary_budget_recovery")
dump(ggplot(bst,aes(factor(budget),est,colour=architecture,group=architecture))+
  geom_hline(yintercept=1/3,linetype="dashed",colour="grey65")+
  geom_line()+geom_pointrange(aes(ymin=pmax(lo,0),ymax=pmin(hi,1)),linewidth=.4)+
  facet_wrap(~process,ncol=3)+scale_y_continuous(labels=percent,limits=c(0,1))+
  scale_colour_manual(values=arch)+
  labs(x="Requested combinations per contrast",y="Focal predictor ranked first",
       colour="Architecture",title="Combination budgets on identical simulated panels",
       caption="The first 32 rows are identical in all budgets. At budget 2048 all 1,128 pairs are used."),"02_budget_recovery",9,5.2)

ref <- subset(read6("reference_signal"),continuations==64 & estimand%in%c("signed","gross") & scenario!="mixed")
v <- rbind(transform(ref,value=signal_var,component="Between conditional means"),
           transform(ref,value=noise_var,component="Within fixed states"))
dump(ggplot(v,aes(process,value,fill=component))+
  geom_col()+facet_grid(estimand~strength,labeller=label_both)+
  scale_fill_manual(values=c("Between conditional means"="#2F8290","Within fixed states"="#D5A25E"))+
  labs(x=NULL,y="Variance (diversity units squared)",fill=NULL,title="State-conditional signal and stochastic variation",
       caption="Six fixed states per scenario and strength. Signal variance is corrected for 64 continuations."),"03_signal_and_noise",9,6)

p <- subset(read6("main_penalties"),experiment=="budget" & budget==128 & method=="temporal")
pq <- rbind(transform(p,lambda=full.contrast,penalty="Shared centered contrast"),
            transform(p,lambda=separate,penalty="Separate signed process"))
dump(ggplot(pq,aes(log10(lambda),fill=penalty))+
  geom_histogram(binwidth=1,center=0,position="dodge",colour="white",linewidth=.25)+
  facet_wrap(~process,ncol=3)+scale_x_continuous(breaks=seq(-6,2,2))+
  scale_fill_manual(values=c("Separate signed process"="#C3712F","Shared centered contrast"="#146578"))+
  labs(x="Selected log10 ridge penalty",y="Inner selections",fill=NULL,
       title="Regularization varies by ecological process",
       caption="Penalty choices come from the inner blocked folds. Multiple selections share each simulated panel."),"04_regularisation",9,5)

di <- subset(I,experiment=="cancellation" & process=="numerical" & predictor=="weather" &
              (architecture=="M0" & estimand=="signed" |
                 architecture=="directional" & estimand%in%c("homogenising","differentiating","gross")))
ds <- mean_ci(di$importance,di[c("scenario","estimand")])
write6(ds,"summary_cancellation_importance")
dump(ggplot(ds,aes(estimand,est,ymin=lo,ymax=hi,colour=estimand))+
  geom_hline(yintercept=0,colour="grey65")+geom_pointrange(linewidth=.5)+
  facet_wrap(~scenario,ncol=2)+scale_colour_brewer(palette="Dark2",guide="none")+
  labs(x=NULL,y="Weather importance",title="Signed and directional predictor importance",
       caption="Intervals summarize Monte Carlo uncertainty across independent fitted panels."),"05_signed_directional",9,6)

T <- read6("main_cancellation_truth")
T$range <- cut(T$weather,breaks=seq(-2,2,length.out=9),include.lowest=TRUE,
               labels=seq(-1.75,1.75,by=.5))
truth <- aggregate(cbind(signed,gross)~scenario+replicate+range,T,mean)
tw <- rbind(transform(truth,value=signed,response="Signed contribution"),
            transform(truth,value=gross,response="Gross contribution"))
tt <- mean_ci(tw$value,tw[c("scenario","range","response")])
tt$x <- as.numeric(as.character(tt$range))
write6(tt,"summary_cancellation_truth")
dump(ggplot(tt,aes(x,est,colour=response,fill=response))+
  geom_hline(yintercept=0,colour="grey65")+geom_ribbon(aes(ymin=lo,ymax=hi),alpha=.15,colour=NA)+
  geom_line(linewidth=.75)+facet_wrap(~scenario,ncol=2)+
  scale_colour_manual(values=c("Gross contribution"="#915483","Signed contribution"="#277888"))+
  scale_fill_manual(values=c("Gross contribution"="#915483","Signed contribution"="#277888"))+
  labs(x="Weather driver",y="Relative Bray–Curtis units",colour=NULL,fill=NULL,
       title="Cancellation of expected signed change",
       caption="Independent validation panels. The underlying pairwise contrast is known analytically."),"06_cancellation",9,6)

ord <- read6("order_importance")
o <- subset(ord,architecture=="M0" & estimand=="signed" &
  ((response=="relative_abundance"&process=="numerical"&predictor=="E1") |
    (response=="incidence" & (process=="expansion"&predictor=="E1" |
       process%in%c("contraction","redistribution")&predictor=="E2"))))
o$first <- o$rank==1
of <- aggregate(cbind(first,improvement)~k+m+process,o,mean)
write6(of,"summary_orders")
dump(ggplot(of,aes(factor(k),factor(m),fill=first))+
  geom_tile(colour="white",linewidth=.7)+
  geom_text(aes(label=sprintf("%.0f%%\n%+.1f%%",100*first,100*improvement)),size=3)+
  facet_wrap(~process,ncol=2)+scale_fill_gradient(low="#edf0eb",high="#76B7A7",limits=c(0,1),
  labels=percent)+
  labs(x="Spatial order",y="Temporal order",fill="First place",title="Recovery and actual predictive skill by order",
       caption="Top entry is first-place recovery. Bottom entry is full improvement over nuisance. Each order has eight panels."),"07_order_validation",8.7,6)

num <- subset(I,experiment=="mechanism"&scenario=="numerical"&process=="numerical"&predictor=="E1" &
                (architecture=="directional"&estimand%in%c("gross","homogenising","differentiating") |
                   architecture%in%c("M0","M1")&estimand=="signed"))
num$effect <- ifelse(num$strength==0,"Environmental null","Environmental mechanism")
dump(ggplot(num,aes(estimand,improvement,fill=effect))+
  geom_hline(yintercept=0,colour="grey65")+geom_boxplot(outlier.alpha=.23)+
  facet_wrap(~architecture,nrow=1)+scale_fill_manual(values=c("#4D969A","#CDB58C"))+
  labs(x=NULL,y="Held-out improvement over nuisance",fill=NULL,title="Numerical-process environmental validation",
       caption="Each box summarizes 100 independent panels. Improvement uses the full environmental predictor set.")+
  theme(axis.text.x=element_text(angle=27,hjust=1)),"08_numerical",9,5)

fit <- read6("architecture_selection")
dump(ggplot(fit,aes(architecture,relative_gain_over_nuisance,fill=architecture))+
  geom_hline(yintercept=0,colour="grey65")+geom_col(width=.67)+
  facet_wrap(~method)+scale_fill_manual(values=arch,guide="none")+
  scale_y_continuous(labels=percent)+
  labs(x=NULL,y="Joint process improvement",title="Model comparison against the nuisance baseline",
       caption="Identical held-out rows and allocation draws. The primary decision also checks endpoint compatibility."),"09_model_comparison",9,5)

L <- read6("lake_importance")
selected <- read6("selected_architecture")$architecture
L <- subset(L,design=="temporal" & ((architecture==selected & estimand=="signed") |
                  (architecture=="directional" & estimand%in%c("gross","homogenising","differentiating"))))
L <- L[is.finite(L$importance),]
dump(ggplot(L,aes(predictor,process,fill=importance))+
  geom_tile(colour="white",linewidth=.55)+facet_grid(dataset+response~estimand)+
  scale_fill_gradient2(low="#A54D43",mid="#F7F5F0",high="#247886",midpoint=0)+
  labs(x=NULL,y=NULL,fill="Predictive importance",title="Swedish lake environmental attribution by response direction",
       caption="Predictive Shapley values from temporal holdouts. Empty cells indicate an unavailable process.")+
  theme(axis.text.x=element_text(angle=47,hjust=1),strip.text.y=element_text(size=8)),
  "10_lake_attribution",11.5,9)
