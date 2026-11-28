source("docs/experimental/spatiotemporal/phase6_validation/scripts/common.R")
s <- read6("main_scores")
a <- subset(s,experiment=="budget" & budget==128 & estimand=="joint" & process=="total" &
                 coalition%in%c(0,7) & is.na(sensitivity_label))
agg <- aggregate(cbind(loss,incompatible_endpoint,elapsed)~architecture+method+coalition,a,mean)
full <- merge(subset(agg,coalition==7),subset(agg,coalition==0,c(architecture,method,loss)),
              by=c("architecture","method"),suffixes=c("","_nuisance"))
base <- subset(full,architecture=="M0",c(method,loss))
names(base)[2] <- "M0_loss"
full <- merge(full,base,by="method")
full$relative_gain_over_M0 <- 1-full$loss/full$M0_loss
full$relative_gain_over_nuisance <- 1-full$loss/full$loss_nuisance
good <- aggregate(cbind(gain=relative_gain_over_M0,environmental=relative_gain_over_nuisance,
                        incompatible=incompatible_endpoint)~architecture,full,
  function(x) c(min=min(x),max=max(x)))
eligible <- good$architecture[good$gain[,"min"]>.02 & good$incompatible[,"max"]<=.001 &
                                    good$environmental[,"min"]>0]
selected <- if(length(eligible)) {
  if("M1"%in%eligible) "M1" else if("M2_equal"%in%eligible) "M2_equal" else "M2_reliability"
} else "M0"
full$selected <- full$architecture==selected
write6(full,"architecture_selection")
write6(data.frame(architecture=selected,minimum_joint_loss_gain=.02,maximum_incompatible_endpoint=.001,
                  criterion="improvement over M0 and nuisance in both matched blocked designs"),
       "selected_architecture")
