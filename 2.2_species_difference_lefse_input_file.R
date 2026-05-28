
setwd("/data/project/2.ARG/4.THSBC_phenotype")
pheno<-read.table("phenotype_1048.txt",header=T)
pheno<-pheno[!is.na(pheno$no_antibiotic_use_a),]
# ids<-pheno[c(which(pheno$normal==1),which(pheno$preterm==1)),"id"]
ids<-pheno$id
pheno$antibiotic<-"Non-user"
pheno$antibiotic[which(pheno$no_antibiotic_use_a==0)]<-"User"
pheno$preterm<-gsub("0","Normal delievering",pheno$preterm)
pheno$preterm<-gsub("1","Preterm",pheno$preterm)

pheno<-pheno[pheno$id%in%ids,]

setwd("/data/project/2.ARG/5.THSBC_metaphlan")
metaphlan<-read.table("THSBC_metaphlan4_1048.txt",header=T)
colnames(metaphlan)<-gsub("d_metagenome","",colnames(metaphlan))
colnames(metaphlan)<-gsub("V1_","T",colnames(metaphlan))
colnames(metaphlan)<-gsub("X","T",colnames(metaphlan))
metaphlan<-metaphlan[,c("clade_name",ids)]

id<-c("id",gsub("T","",pheno$id))
antibiotic<-c("antibiotic",pheno$antibiotic)
preterm<-c("preterm",pheno$preterm)
cep<-c("cep",pheno$cephalosporin_antibiotic_use_a)
pen<-c("cep",pheno$penicillin_antibiotic_use_a)

metaphlan2<-rbind(id,antibiotic,metaphlan)
write.table(metaphlan2,"/data/project/2.ARG/3.result/11.lefse/1.antibiotic/lefsedata.txt",col.names=F,row.names=F,sep="\t",quote=F)

metaphlan2<-rbind(id,preterm,metaphlan)
write.table(metaphlan2,"/data/project/2.ARG/3.result/11.lefse/2.preterm/lefsedata.txt",col.names=F,row.names=F,sep="\t",quote=F)

metaphlan2<-rbind(id,cep,metaphlan)
write.table(metaphlan2,"/data/project/2.ARG/3.result/11.lefse/3.cep/lefsedata.txt",col.names=F,row.names=F,sep="\t",quote=F)

metaphlan2<-rbind(id,pen,metaphlan)
write.table(metaphlan2,"/data/project/2.ARG/3.result/11.lefse/4.pen/lefsedata.txt",col.names=F,row.names=F,sep="\t",quote=F)


phenoanti<-pheno[which(pheno$antibiotic=="User"),]
ids2<-phenoanti$id
metaphlan2<-metaphlan[,c("clade_name",ids2)]

id<-c("id",gsub("T","",phenoanti$id))
preterm<-c("preterm",phenoanti$preterm)
metaphlan3<-rbind(id,preterm,metaphlan2)

datas<-metaphlan3[c(-1,-2),-1]
datas<-sapply(datas,as.numeric)
removerowswhich(rowSums(datas)==0)

write.table(metaphlan3,"/data/project/2.ARG/3.result/10.lefse/3.preterm_withinanti/lefsedata.txt",col.names=F,row.names=F,sep="\t",quote=F)

