library(dplyr)
library(tidyr)
library(stringr)

path<-read.delim("/data/project/2.ARG/6.humann/webirth_pathabundance_unstratified.tsv")
colnames(path)<-gsub(".merged_Abundance","",colnames(path))
colnames(path)[1]<-"Pathway"
colnames(path)<-gsub("_.*","",colnames(path))
rownames(path)<-path$Pathway
path<-path[,-1]

setwd("/data/project/2.ARG/4.webirth_phenotype")
pheno<-read.table("phenotype_1384.txt",header=T)
pheno<-pheno[!is.na(pheno$anti_v1),]

path<-path[,grep("V1",colnames(path))]
colnames(path)<-gsub("V1","",colnames(path))
path_orign<-path[,pheno$id]


webirthpheno2<-read.table("/data/project/2.ARG/4.webirth_phenotype/phenotype2_1315.txt")

results_select<-read.table("/data/project/2.ARG/6.humann/results/THSBC_humann_score_linner.txt")
path<-path_orign[intersect(results_select$taxon,rownames(path_orign)),]


zscore_transform <- function(matrix_data) {
  row_names <- rownames(matrix_data)
  col_names <- colnames(matrix_data)
  scaled_data <- t(scale(t(matrix_data)))
  rownames(scaled_data) <- row_names
  colnames(scaled_data) <- col_names
  return(scaled_data)
}
min_nonzero <- min(path[path > 0], na.rm = TRUE)
# path<-path[c(-1,-2),]
# path<-path[-which(rowSums(path)==0),]

path[path == 0] <- min_nonzero/2
path2<-zscore_transform(path)

abundance_matrix<-path2
phenotype_data<-webirthpheno2

results <- data.frame(
taxon = rownames(abundance_matrix),
estimate = NA,
std_error = NA,
p_value = NA,
stringsAsFactors = FALSE
)

for(i in 1:nrow(abundance_matrix)) {
	  test_data <- data.frame(
		  abundance = abundance_matrix[i,],
		  samplescores = phenotype_data$samplescores,
		  age = phenotype_data$age,
		  BMI = phenotype_data$BMI,
		  MET_q = factor(phenotype_data$MET_q),
		  parity = factor(phenotype_data$parity)
		)
		model_formula <- formula(abundance ~ samplescores + age + BMI + MET_q + parity)
    model <- try(glm(model_formula, data=test_data), silent=TRUE)
    

    if(!inherits(model, "try-error")) {
      summary_model <- summary(model)
      results$estimate[i] <- summary_model$coefficients[2,1]
      results$std_error[i] <- summary_model$coefficients[2,2]
      results$p_value[i] <- summary_model$coefficients[2,4]
    } else {
      results$estimate[i] <- NA
      results$std_error[i] <- NA
      results$p_value[i] <- NA
    }
}

results_webirth<-results[which(results$p_value<0.05),]
results_THSBC<-read.table("/data/project/2.ARG/6.humann/results/THSBC_humann_score_linner.txt")

rownames(results_THSBC)<-results_THSBC$taxon
results_THSBC<-results_THSBC[results_webirth$taxon,]

a<- results_webirth$estimate>0
b<- results_THSBC$estimate>0
c<- a==b

results_THSBC_prove<-results_THSBC[c,]
results_webirth_prove<-results_webirth[c,]

write.table(results,"/data/project/2.ARG/6.humann/results/webirth_humann_score_linner_all.txt")
write.table(results_webirth_prove,"/data/project/2.ARG/6.humann/results/webirth_humann_score_linner_prove.txt")
write.table(results_THSBC_prove,"/data/project/2.ARG/6.humann/results/THSBC_humann_score_linner_prove.txt")
