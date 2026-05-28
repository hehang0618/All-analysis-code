
antibiotic<-read.table("/data/project/2.ARG/3.result/11.lefse/1.antibiotic/lefsedata_antibiotic.res",sep="\t",header=F)
antibiotic<-antibiotic[!is.na(antibiotic$V4),]
colnames(antibiotic)<-c("name","mean","group","LDA","p.adj")

# setwd("/data/project/2.ARG/4.THSBC_phenotype")
# pheno<-read.table("phenotype_1048.txt",header=T)
# pheno<-pheno[!is.na(pheno$no_antibiotic_use_a),]
# ids<-pheno[c(which(pheno$normal==1),which(pheno$preterm==1)),"id"]
# setwd("/data/project/2.ARG/5.THSBC_metaphlan")
# metaphlan<-read.table("THSBC_metaphlan4_1048.txt",header=T)
# colnames(metaphlan)<-gsub("d_metagenome","",colnames(metaphlan))
# colnames(metaphlan)<-gsub("V1_","T",colnames(metaphlan))
# colnames(metaphlan)<-gsub("X","T",colnames(metaphlan))
# metaphlan<-metaphlan[,c("clade_name",ids)]
# rownames(metaphlan)<-metaphlan[,1]
# metaphlan<-metaphlan[,-1]
# prevalence <- 1-apply(metaphlan, 1, function(x) sum(x == 0) / length(x)).
# names(prevalence)<-gsub('\\|','.',names(prevalence))
# saveRDS(prevalence,"/data/project/2.ARG/3.result/12.liner_finddiff/prevalence.rds")
prevalence<-readRDS("/data/project/2.ARG/3.result/12.liner_finddiff/prevalence.rds")


lmantibiotic<-readRDS("/data/project/2.ARG/3.result/12.liner_finddiff/antibiotic.rds")
lmantibiotic<-rbind(lmantibiotic$strain,lmantibiotic$species,lmantibiotic$genus)
lmantibiotic$taxon<-gsub('\\|','.',lmantibiotic$taxon)

antibiotic_intersect<-lmantibiotic[lmantibiotic$taxon%in%antibiotic$name,]
antibiotic_intersect$fdr<-p.adjust(antibiotic_intersect$p_value,method="fdr")

antibiotic_sig<-antibiotic_intersect[which(antibiotic_intersect$fdr<0.05),]

antibiotic_sig$OR <- exp(antibiotic_sig$estimate)
antibiotic_sig$CI_lower <- exp(antibiotic_sig$estimate-antibiotic_sig$std_error)
antibiotic_sig$CI_upper <- exp(antibiotic_sig$estimate+antibiotic_sig$std_error)
antibiotic_sig$OR2 <- sprintf("%.2f (%.2f-%.2f)", 
                        antibiotic_sig$OR, 
                        antibiotic_sig$CI_lower, 
                        antibiotic_sig$CI_upper)
antibiotic_sig$prevalence<-prevalence[antibiotic_sig$taxon]	

	
write.csv(antibiotic_sig,"/data/project/2.ARG/3.result/12.liner_finddiff/antibiotic_OR.csv",row.names=F)


antibiotic_sig <-  antibiotic_sig[order(antibiotic_sig$p_value),]
lmantibiotic$taxon[grep("f__Eubacteriaceae",lmantibiotic$taxon)]




