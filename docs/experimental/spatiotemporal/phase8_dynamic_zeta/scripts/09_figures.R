source("docs/experimental/spatiotemporal/phase8_dynamic_zeta/scripts/common.R")
library(ggplot2)
library(scales)
theme_set(theme_minimal(base_size=11)+theme(plot.title.position="plot",plot.caption.position="plot",
   legend.position="bottom",panel.grid.minor=element_blank(),strip.text=element_text(face="bold")))
pal <- c(loss_hom="#385D91",loss_dif="#4A8AB5",gain_hom="#BD634D",gain_dif="#A27638")
labels <- c(loss_hom="Loss homogenisation",loss_dif="Loss differentiation",
            gain_hom="Gain homogenisation",gain_dif="Gain differentiation")
save <- function(p,name,w=9,h=5.6) {
  ggsave(file.path(root,"figures",paste0(name,".pdf")),p,width=w,height=h,device=cairo_pdf)
  ggsave(file.path(root,"figures",paste0(name,".png")),p,width=w,height=h,dpi=250,bg="white")
}
e <- subset(read8("ecological_examples"),case%in%c("rare_loss","ubiquitous_loss","newly_ubiquitous","redistribution"))
ee <- bind8(lapply(st8_components,function(v) transform(e,component=v,contribution=e[[v]])))
ee$case <- gsub("_"," ",ee$case)
save(ggplot(ee,aes(factor(q),contribution,fill=component))+
  geom_hline(yintercept=0,colour="grey65")+geom_col(width=.63)+facet_wrap(~case,ncol=2)+
  scale_fill_manual(values=pal,labels=labels)+
  labs(x="Combination order",y="Change in normalized dissimilarity",fill=NULL,
       title="How pairwise gain–loss accounting extends to higher orders",
       caption="Each panel changes one taxon. A partially shared loss can reduce dissimilarity through mean richness."),
  "01_mathematical_correspondence")
e <- bind8(lapply(c("incidence","absolute","relative"),function(s) read8(paste0("pair_plot_",s),TRUE)))
save(ggplot(e,aes(reference,direct,colour=component))+geom_abline(colour="grey45")+
  geom_point(alpha=.5,size=1.2)+facet_wrap(~kind,nrow=1)+
  scale_colour_manual(values=pal,labels=labels)+
  labs(x="ecopart pair component",y="Threshold-integrated or incidence component",colour=NULL,
       title="Pairwise component agreement with ecopart",
       caption="Comparison points are defined for both implementations. Error and undefined cases are reported separately."),
  "02_ecopart_agreement",9.7,5.1)
a <- read8("lake_trajectory")
a <- subset(a,metric=="incidence")
o <- aggregate(mean~dataset+q+component,a,mean)
save(ggplot(o,aes(factor(q),mean,fill=component))+geom_hline(yintercept=0,colour="grey65")+
  geom_col(position="dodge")+facet_wrap(~dataset)+scale_fill_manual(values=pal,labels=labels)+
  labs(x="Spatial order",y="Mean annual contribution",fill=NULL,title="Swedish lake gain–loss dynamics across orders",
       caption="Estimates average the sampled contrasts separately at each order."),"03_decomposition_by_order")
s <- read8("sim_skill")
e <- subset(s,cell%in%c("baseline","null")&metric=="incidence"&target=="dynamic"&validation=="temporal"&
   model=="independent"&((grepl("^loss",component)&feature=="E2")|(grepl("^gain",component)&feature=="E1")))
save(ggplot(e,aes(factor(q),first,fill=cell))+
  geom_col(position="dodge",width=.65)+geom_text(aes(label=sprintf("%+.1f%%",100*skill)),
   position=position_dodge(width=.65),angle=90,hjust=-.12,size=2.7)+
  facet_wrap(~component,ncol=2,labeller=as_labeller(labels))+scale_y_continuous(labels=percent,breaks=seq(0,1,.25))+
  coord_cartesian(ylim=c(0,1.24))+scale_fill_manual(values=c(baseline="#247989",null="#B9A984"))+
  labs(x="Spatial order",y="Mechanism driver ranked first",fill=NULL,title="Higher-order predictor recovery and held-out skill",
       caption="Bar heights are rank frequencies. Text gives full-model skill relative to the nuisance baseline."),
  "04_predictor_recovery",9,6.5)
v <- subset(s,cell%in%c("baseline","proxy03","proxy06","proxy09")&q==2&metric=="incidence"&
  target=="dynamic"&validation=="temporal"&model=="independent"&!grouped&
  component%in%c("gain_hom","gain_dif")&feature%in%c("E1","proxy"))
v$rho <- c(baseline=0,proxy03=.3,proxy06=.6,proxy09=.9)[v$cell]
save(ggplot(v,aes(rho,first,colour=feature))+geom_line()+geom_point(size=2.5)+
  facet_wrap(~component,labeller=as_labeller(labels))+scale_y_continuous(labels=percent,limits=c(0,1))+
  scale_x_continuous(breaks=c(0,.3,.6,.9))+scale_colour_manual(values=c(E1="#196778",proxy="#B87647"))+
  labs(x="Nominal environment–proxy correlation",y="Fraction ranking first",colour="Predictor",
       title="Correlated proxies compete with the generator variable",
       caption="The proxy is inert. Intermediate correlations are screening cells with eight panels."),"05_correlated_predictors")
x <- read8("fish_summary")
save(ggplot(x,aes(factor(q),mean,colour=component,group=component))+
  geom_hline(yintercept=0,colour="grey65")+geom_line()+geom_point(size=2)+facet_wrap(~metric)+
  scale_colour_manual(values=pal,labels=labels)+
  labs(x="Spatial order",y="Mean gain–loss component",colour=NULL,
       title="Incidence and abundance accounting in the Swedish fish data",
       caption="Waterbodies are weighted equally. Each order has its own eligible waterbodies."),"06_incidence_abundance",9.6,5.3)
x <- subset(read8("sim_prediction"),cell=="baseline"&target=="dynamic"&validation=="temporal"&
             information=="full"&model%in%c("independent","reconciled")&metric=="incidence")
save(ggplot(x,aes(factor(q),rmse,colour=model,group=model))+
  geom_line()+geom_point(size=2.3)+facet_wrap(~component,scales="free_y",ncol=3,
    labeller=as_labeller(c(labels,total="Final dissimilarity")))+
  scale_colour_manual(values=c(independent="#8C7351",reconciled="#226D7C"))+
  labs(x="Spatial order",y="Held-out RMSE",colour=NULL,title="Independent versus bounded dynamic prediction",
       caption="Vertical scales vary across facets. Compatibility frequencies are recorded in the companion table."),
  "07_reconciliation",9,6)
x <- subset(read8("lake_importance"),task=="dynamic"&validation=="temporal"&!reorganisation&
    metric=="incidence"&model=="independent"&q%in%c(2,6)&component!="total")
x$geo <- ifelse(x$adjust,"Geography in baseline","Without geography")
save(ggplot(x,aes(feature,factor(component,levels=st8_components,labels=labels),fill=importance))+
  geom_tile(colour="white",linewidth=.6)+facet_grid(dataset+q~geo)+
  scale_fill_gradient2(low="#A96250",mid="#F6F2ED",high="#22798A",midpoint=0)+
  labs(x=NULL,y=NULL,fill="Importance",title="Swedish lake environmental importance with and without geography",
       caption="Predictive Shapley attribution on the same temporal holdouts. Positions and distances enter the adjusted baseline.")+
  theme(axis.text.x=element_text(angle=22,hjust=1),axis.text.y=element_text(size=8)),
  "08_geography",10,9)
x <- subset(read8("lake_trajectory"),q==2&metric=="incidence")
save(ggplot(x,aes(final,mean,colour=component))+
  geom_hline(yintercept=0,colour="grey65")+geom_line(linewidth=.7)+
  facet_wrap(~dataset,ncol=1)+scale_colour_manual(values=pal,labels=labels)+
  labs(x="Final survey year",y="Mean annual contribution",colour=NULL,
       title="Temporal trajectories of homogenisation and differentiation",
       caption="Matched pairs at one-calendar-year lag. Negative contributions homogenise."),"09_trajectories",9,7.2)
d <- data.frame(x=c(1,2,3,4),y=rep(2,4),
  description=c("Spatial\nOne survey\nTurnover and nestedness","Local temporal\nOne site\nPairwise loss and gain",
   "Mixed\nMultiple sites and surveys\nJoint dissimilarity",
   "Dynamic change\nThe same sites at two times\nFour gain–loss components"))
save(ggplot(d,aes(x,y))+geom_tile(width=.88,height=.85,fill=c("#E4ECE9","#E4ECE9","#E4ECE9","#EFE7DB"),
       colour="#6D8B89",linewidth=.45)+geom_text(aes(label=description),size=3.65,lineheight=1.14)+
  annotate("segment",x=.68,xend=3.32,y=2.88,yend=2.88,colour="#5D7D79")+
  annotate("text",x=2,y=3.1,label="Complete joint set of observed site–time combinations",size=3.85)+
  annotate("text",x=4,y=3.1,label="Matched endpoint contrasts",size=3.85)+
  annotate("text",x=2.5,y=.92,label="Native MS-GDUM basis  ·  Blocked evaluation  ·  Incidence and numerical composition",size=3.7)+
  coord_cartesian(xlim=c(.45,4.55),ylim=c(.5,3.48))+theme_void(base_size=12)+
  labs(title="Four complementary responses in ST-MS-GDUM"),"10_framework",11,4.7)
