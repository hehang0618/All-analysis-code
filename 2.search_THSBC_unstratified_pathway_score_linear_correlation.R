library(dplyr)
library(tidyr)
library(stringr)

path<-read.delim("/data/project/2.ARG/6.humann/TSBC_humann3_pathabundance_1048_230223_unstratified2.tsv")
colnames(path)<-gsub(".merged_Abundance","",colnames(path))
colnames(path)<-gsub("X","",colnames(path))
colnames(path)<-gsub("V1_","",colnames(path))
colnames(path)<-paste("T",colnames(path),sep="")
colnames(path)[1]<-"Pathway"
rownames(path)<-path$Pathway
path<-path[,-1]

pheno<-read.table("/data/project/2.ARG/4.THSBC_phenotype/phenotype2_1045.txt",header=T)
path<-path[,pheno$id]


zscore_transform <- function(matrix_data) {
  row_names <- rownames(matrix_data)
  col_names <- colnames(matrix_data)
  scaled_data <- t(scale(t(matrix_data)))
  rownames(scaled_data) <- row_names
  colnames(scaled_data) <- col_names
  return(scaled_data)
}
min_nonzero <- min(path[path > 0], na.rm = TRUE)
path<-path[c(-1,-2),]

path[path == 0] <- min_nonzero/2
path2<-zscore_transform(path)

abundance_matrix<-path2
phenotype_data<-pheno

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
results$fdr<-p.adjust(results$p_value,method="BH")
results_select<-results[which(results$fdr<0.05),]
write.table(results_select,"/data/project/2.ARG/6.humann/results/THSBC_humann_score_linner.txt")
