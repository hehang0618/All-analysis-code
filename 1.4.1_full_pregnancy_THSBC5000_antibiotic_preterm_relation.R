library(logistf)

combined_data<-read.table("/data/project/2.ARG/4.THSBC_phenotype/THSBC.txt")

fit <- logistf(preterm ~ fullanti + age + BMI + factor(MET_q) + factor(parity),data = combined_data)

fit_firth1 <- logistf(preterm ~ cephalosporin + age + BMI + 
                      factor(MET_q) + factor(parity),
                      data = combined_data)

fit_firth2 <- logistf(preterm ~ penicillin + age + BMI + 
                      factor(MET_q) + factor(parity),
                      data = combined_data)

fit_firth3 <- logistf(preterm ~ quinolones + age + BMI + 
                      factor(MET_q) + factor(parity),
                      data = combined_data)
					  
fit_firth4 <- logistf(preterm ~ macrolide + age + BMI + 
                      factor(MET_q) + factor(parity),
                      data = combined_data)
					  
fit_firth5 <- logistf(preterm ~ other + age + BMI + 
                      factor(MET_q) + factor(parity),
                      data = combined_data)
					  

results <- data.frame(
  Antibiotic = c("All antibiotic usage","Cephalosporin", "Penicillin","Quinolones","Macrolide", "Other antibiotic"),
  estimate = c(
    coef(fit)["fullanti"],
    coef(fit_firth1)["cephalosporin"],
    coef(fit_firth2)["penicillin"],
	coef(fit_firth3)["quinolones"],
	coef(fit_firth4)["macrolide"],
    coef(fit_firth5)["other"]
  ),
  lower = c(
    fit$ci.lower["fullanti"],
    fit_firth1$ci.lower["cephalosporin"],
    fit_firth2$ci.lower["penicillin"],
	fit_firth3$ci.lower["quinolones"],
	fit_firth4$ci.lower["macrolide"],
    fit_firth5$ci.lower["other"]
  ),
  upper = c(
    fit$ci.upper["fullanti"],
    fit_firth1$ci.upper["cephalosporin"],
    fit_firth2$ci.upper["penicillin"],
	fit_firth3$ci.upper["quinolones"],
	fit_firth4$ci.upper["macrolide"],
    fit_firth5$ci.upper["other"]
  ),
  Pvalue=c(
    fit$prob["fullanti"],
    fit_firth1$prob["cephalosporin"],
    fit_firth2$prob["penicillin"],
	fit_firth3$prob["quinolones"],
	fit_firth4$prob["macrolide"],
    fit_firth5$prob["other"]
))


results$OR <- exp(results$estimate)
results$CI_lower <- exp(results$lower)
results$CI_upper <- exp(results$upper)


results$OR <- sprintf("%.2f (%.2f-%.2f)", 
                        results$OR, 
                        results$CI_lower, 
                        results$CI_upper)
