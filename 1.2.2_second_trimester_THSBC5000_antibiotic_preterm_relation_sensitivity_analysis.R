library(logistf)

combined_data<-read.table("/data/project/2.ARG/4.THSBC_phenotype/THSBC.txt")
combined_data$vaginitis_treat_prep[is.na(combined_data$vaginitis_treat_prep)]<-0
combined_data<-combined_data[-which(combined_data$vaginitis_treat_prep==1),]

combined_data<-combined_data[!is.na(combined_data$no_antibiotic_use_b),]


fit <- logistf(preterm ~ anti_b + age + BMI + factor(MET_q) + factor(parity),data = combined_data)

fit_firth1 <- logistf(preterm ~ cephalosporin_antibiotic_use_b + age + BMI +
                      factor(MET_q) + factor(parity),
                      data = combined_data)

fit_firth2 <- logistf(preterm ~ penicillin_antibiotic_use_b + age + BMI +
                      factor(MET_q) + factor(parity),
                      data = combined_data)
					  
fit_firth3 <- logistf(preterm ~ other_antibiotic_b + age + BMI +
                      factor(MET_q) + factor(parity),
                      data = combined_data)

results <- data.frame(
  Antibiotic = c("All antibiotic usage","Cephalosporin", "Penicillin", "Other antibiotic"),
  estimate = c(
	coef(fit)["anti_b"],
    coef(fit_firth1)["cephalosporin_antibiotic_use_b"],
    coef(fit_firth2)["penicillin_antibiotic_use_b"],
    coef(fit_firth3)["other_antibiotic_b"]
  ),
  lower = c(
    fit$ci.lower["anti_b"],
    fit_firth1$ci.lower["cephalosporin_antibiotic_use_b"],
    fit_firth2$ci.lower["penicillin_antibiotic_use_b"],
    fit_firth3$ci.lower["other_antibiotic_b"]
  ),
  upper = c(
    fit$ci.upper["anti_b"],
    fit_firth1$ci.upper["cephalosporin_antibiotic_use_b"],
    fit_firth2$ci.upper["penicillin_antibiotic_use_b"],
    fit_firth3$ci.upper["other_antibiotic_b"]
  ),
  Pvalue=c(
  fit$prob["anti_b"],
  fit_firth1$prob["cephalosporin_antibiotic_use_b"],
  fit_firth2$prob["penicillin_antibiotic_use_b"],
  fit_firth3$prob["other_antibiotic_b"]
))


results$OR <- exp(results$estimate)
results$CI_lower <- exp(results$lower)
results$CI_upper <- exp(results$upper)


results$OR <- sprintf("%.2f (%.2f-%.2f)", 
                        results$OR, 
                        results$CI_lower, 
                        results$CI_upper)
