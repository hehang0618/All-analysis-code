
split_taxonomy <- function(metaphlan_data) {
  presence_matrix <- metaphlan_data[, -1] > 0
  presence_frequency <- rowSums(presence_matrix) / ncol(presence_matrix)
  metaphlan_data <- metaphlan_data[presence_frequency >= 0.01, ]
  
  strain_data<-metaphlan_data[grep("t__",metaphlan_data$clade_name),]
  rownames(strain_data)<-strain_data$clade_name
  strain_data<-strain_data[,-1]
  
  species_data<-metaphlan_data[grep("s__",metaphlan_data$clade_name),]
  species_data<-species_data[-grep("t__",species_data$clade_name),]
  rownames(species_data)<-species_data$clade_name
  species_data<-species_data[,-1]
  
  genus_data<-metaphlan_data[grep("g__",metaphlan_data$clade_name),]
  genus_data<-genus_data[-grep("s__",genus_data$clade_name),]  
  rownames(genus_data)<-genus_data$clade_name
  genus_data<-genus_data[,-1]
  
  return(list(genus=genus_data, species=species_data, strain=strain_data))
}

clr_transform <- function(abundance_matrix) {
  row_names <- rownames(abundance_matrix)
  col_names <- colnames(abundance_matrix)

  abundance_matrix <- as.matrix(abundance_matrix)
  min_nonzero <- min(abundance_matrix[abundance_matrix > 0], na.rm = TRUE)
  print(min_nonzero/2)
  abundance_matrix[abundance_matrix == 0] <- min_nonzero/2
  geo_means <- apply(abundance_matrix, 1, function(x) exp(mean(log(x))))
  clr_matrix <- sweep(log(abundance_matrix), 1, log(geo_means), "-")
  rownames(clr_matrix) <- row_names
  colnames(clr_matrix) <- col_names
  return(clr_matrix)
}

zscore_transform <- function(matrix_data) {
  row_names <- rownames(matrix_data)
  col_names <- colnames(matrix_data)
  scaled_data <- t(scale(t(matrix_data)))
  rownames(scaled_data) <- row_names
  colnames(scaled_data) <- col_names
  return(scaled_data)
}

run_glm_analysis <- function(abundance_matrix, phenotype_data, tax_names,group) {

  abundance_matrix
  results <- data.frame(
    taxon = tax_names,
    estimate = NA,
    std_error = NA,
    p_value = NA,
    stringsAsFactors = FALSE
  )
  
  for(i in 1:nrow(abundance_matrix)) {
	if(group=="preterm"){
	  test_data <- data.frame(
		  abundance = abundance_matrix[i,],
		  preterm = phenotype_data$preterm,
		  age = phenotype_data$age,
		  BMI = phenotype_data$BMI,
		  MET_q = factor(phenotype_data$MET_q),
		  parity = factor(phenotype_data$parity)
		)
		model_formula <- formula(preterm ~ abundance + age + BMI + MET_q + parity)
        model <- try(glm(model_formula, data=test_data,family=binomial(link="logit")), silent=TRUE)
	}
	if(group=="antibiotic"){
	  test_data <- data.frame(
		  abundance = abundance_matrix[i,],
		  antibiotic = phenotype_data$antibiotic,
		  age = phenotype_data$age,
		  BMI = phenotype_data$BMI,
		  MET_q = factor(phenotype_data$MET_q),
		  parity = factor(phenotype_data$parity)
		)	
		model_formula <- formula(abundance ~ antibiotic + age + BMI + MET_q + parity)
        model <- try(glm(model_formula, data=test_data), silent=TRUE)
	}
    
    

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
  results$fdr <- p.adjust(results$p_value, method="BH")
  return(results)
}

setwd("/data/project/2.ARG/4.THSBC_phenotype")
pheno<-read.table("phenotype_1048.txt",header=T)
pheno<-pheno[!is.na(pheno$no_antibiotic_use_a),]

ids<-pheno[c(which(pheno$normal==1),which(pheno$preterm==1)),"id"]

pheno$antibiotic<-0
pheno$antibiotic[which(pheno$no_antibiotic_use_a==0)]<-1

rownames(pheno)<-pheno$id
pheno<-pheno[ids,]

setwd("/data/project/2.ARG/5.THSBC_metaphlan")
metaphlan<-read.table("THSBC_metaphlan4_1048.txt",header=T)
colnames(metaphlan)<-gsub("d_metagenome","",colnames(metaphlan))
colnames(metaphlan)<-gsub("V1_","T",colnames(metaphlan)) 
colnames(metaphlan)<-gsub("X","T",colnames(metaphlan))
metaphlan<-metaphlan[,c("clade_name",ids)]


tax_levels <- split_taxonomy(metaphlan)
results_list <- list()
for(level in names(tax_levels)) {
	current_data <- tax_levels[[level]]
	clr_matrix <- clr_transform(current_data)
	zscore_matrix <- zscore_transform(clr_matrix)
	group<-"preterm"
	results <- run_glm_analysis(zscore_matrix, pheno, rownames(zscore_matrix),group)
	results_list[[level]] <- results
}
saveRDS(results_list,"/data/project/2.ARG/3.result/12.liner_finddiff/preterm.rds")


setwd("/data/project/2.ARG/4.THSBC_phenotype")
pheno<-read.table("phenotype_1048.txt",header=T)
pheno<-pheno[!is.na(pheno$no_antibiotic_use_a),]

ids<-pheno$id
pheno$antibiotic<-0
pheno$antibiotic[which(pheno$no_antibiotic_use_a==0)]<-1

setwd("/data/project/2.ARG/5.THSBC_metaphlan")
metaphlan<-read.table("THSBC_metaphlan4_1048.txt",header=T)
colnames(metaphlan)<-gsub("d_metagenome","",colnames(metaphlan))
colnames(metaphlan)<-gsub("V1_","T",colnames(metaphlan)) 
colnames(metaphlan)<-gsub("X","T",colnames(metaphlan))
metaphlan<-metaphlan[,c("clade_name",ids)]


tax_levels <- split_taxonomy(metaphlan)
results_list <- list()
for(level in names(tax_levels)) {
	current_data <- tax_levels[[level]]
	clr_matrix <- clr_transform(current_data)
	zscore_matrix <- zscore_transform(clr_matrix)
	group<-"antibiotic"
	results <- run_glm_analysis(zscore_matrix, pheno, rownames(zscore_matrix),group)
	results_list[[level]] <- results
}
saveRDS(results_list,"/data/project/2.ARG/3.result/12.liner_finddiff/antibiotic.rds")



