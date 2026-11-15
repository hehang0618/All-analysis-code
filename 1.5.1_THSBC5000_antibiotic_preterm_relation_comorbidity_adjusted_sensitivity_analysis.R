library(logistf)
library(haven)

combined_data<-read.table("/data/project/2.ARG/4.THSBC_phenotype/THSBC.txt")

# maternal comorbidities
gdm<-read_dta("/data/project/2.ARG/4.THSBC_phenotype/bloodsuger/gdmfinal_西湖大学.dta")
combined_data$GDM<-gdm$GDM_final[match(as.numeric(combined_data$id),as.numeric(gdm$id))]
combined_data$GDM3<-factor(ifelse(is.na(combined_data$GDM)|combined_data$GDM==9,"unknown",
                                  ifelse(combined_data$GDM==1,"yes","no")),
                           levels=c("no","yes","unknown"))
combined_data$elevBP<-as.integer(as.numeric(combined_data$sbp_a_1)>=140|as.numeric(combined_data$dbp_a_1)>=90)
combined_data$hypoT<-as.integer(combined_data$hypothyroidism_prep==1)
combined_data$hyperT<-as.integer(combined_data$hyperthyroidism_prep==1)

base<-" + age + BMI + factor(MET_q) + factor(parity)"

# M0 is the main model, M1-M4 add maternal comorbidities
models<-c(
  M0 = base,
  M1 = paste0(base," + GDM3"),
  M2 = paste0(base," + elevBP"),
  M3 = paste0(base," + hypoT + hyperT"),
  M4 = paste0(base," + GDM3 + elevBP + hypoT + hyperT")
)

exposures<-data.frame(
  Group=c(rep("All pregnancy",6),rep("First trimester",4),rep("Second trimester",4),rep("Third trimester",4)),
  Antibiotic=c("All antibiotic usage","Cephalosporin","Penicillin","Quinolones","Macrolide","Other antibiotic",
               "All antibiotic usage","Cephalosporin","Penicillin","Other antibiotic",
               "All antibiotic usage","Cephalosporin","Penicillin","Other antibiotic",
               "All antibiotic usage","Cephalosporin","Penicillin","Other antibiotic"),
  variable=c("fullanti","cephalosporin","penicillin","quinolones","macrolide","other",
             "anti_a","cephalosporin_antibiotic_use_a","penicillin_antibiotic_use_a","other_antibiotic_a",
             "anti_b","cephalosporin_antibiotic_use_b","penicillin_antibiotic_use_b","other_antibiotic_b",
             "anti_c","cephalosporin_antibiotic_use_c","penicillin_antibiotic_use_c","other_antibiotic_c"),
  window=c(rep("all",10),rep("b",4),rep("c",4)),
  stringsAsFactors=FALSE
)

results<-data.frame()

for(i in 1:nrow(exposures)){
  combined_data_sub<-combined_data
  if(exposures$window[i]=="b") combined_data_sub<-combined_data_sub[!is.na(combined_data_sub$no_antibiotic_use_b),]
  if(exposures$window[i]=="c") combined_data_sub<-combined_data_sub[!is.na(combined_data_sub$no_antibiotic_use_c),]
  combined_data_sub<-combined_data_sub[!is.na(combined_data_sub[[exposures$variable[i]]]),]

  for(m in names(models)){
    fit<-logistf(as.formula(paste0("preterm ~ ",exposures$variable[i],models[m])),data=combined_data_sub)
    results<-rbind(results,data.frame(
      Group=exposures$Group[i],
      Antibiotic=exposures$Antibiotic[i],
      Model=m,
      users=sum(combined_data_sub[[exposures$variable[i]]]==1),
      n=nrow(combined_data_sub),
      estimate=coef(fit)[exposures$variable[i]],
      lower=fit$ci.lower[exposures$variable[i]],
      upper=fit$ci.upper[exposures$variable[i]],
      Pvalue=fit$prob[exposures$variable[i]]
    ))
  }
}

results$OR<-exp(results$estimate)
results$CI_lower<-exp(results$lower)
results$CI_upper<-exp(results$upper)

results$OR<-sprintf("%.2f (%.2f-%.2f)",
                    results$OR,
                    results$CI_lower,
                    results$CI_upper)
