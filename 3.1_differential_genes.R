library(dplyr)
library(tibble)
library(tidyr)
library(ggplot2)

mat<-read.table("/data/project/2.ARG/4.THSBC_phenotype/phenotype_1045.txt")
mat$antibiotic[which(mat$no_antibiotic_use_a==1)]<-0
mat$antibiotic[which(mat$no_antibiotic_use_a==0)]<-1


tongjimat<-readRDS("/data/project/2.ARG/LA_an_sp_CPM.rds")
tongjimat<-as.data.frame(tongjimat)
rownames(tongjimat)<-tongjimat$id


id<-intersect(mat$id,tongjimat$id)
mat<-mat[mat$id%in%id,]

tongjimat_filtered<-tongjimat[mat$id,]


tongjimat_filtered<-tongjimat_filtered[,setdiff(colnames(tongjimat_filtered),names(colSums(tongjimat_filtered[,-1])[colSums(tongjimat_filtered[,-1])==0]))]

results <- data.frame(
  feature = colnames(tongjimat_filtered)[-1],  
  pvalue = NA,
  fc = NA
)

for(i in 2:ncol(tongjimat_filtered)) {
  current_feature <- colnames(tongjimat_filtered)[i]
  treated_values <- tongjimat_filtered[mat$antibiotic == 1, current_feature]
  control_values <- tongjimat_filtered[mat$antibiotic == 0, current_feature]
  test_result <- wilcox.test(treated_values, control_values)
  mean_treated <- mean(treated_values)
  mean_control <- mean(control_values)
  fc <- log2((mean_treated + 1e-10) / (mean_control + 1e-10))
  results$pvalue[i-1] <- test_result$p.value
  results$fc[i-1] <- fc
}


results$padj <- p.adjust(results$pvalue, method = "BH")


sig_results <- results[which(results$padj < 0.05), ]
sig_features <- sig_results$feature

plot_data <- as.matrix(tongjimat_filtered[, sig_features])
rownames(plot_data) <- tongjimat_filtered$id


plot_data_long <- as.data.frame(plot_data[, sig_results$feature])
plot_data_long$Group <- ifelse(mat$antibiotic == 1, "Antibiotic", "No Antibiotic")
plot_data_long$Sample <- rownames(plot_data)
plot_data_long <- pivot_longer(plot_data_long, 
                             cols = sig_results$feature,
                             names_to = "Feature",
                             values_to = "Value")


summary_stats <- plot_data_long %>%
  group_by(Feature, Group) %>%
  summarise(
    non_zero_prop = mean(Value > 0) * 100,  
    mean_abundance = mean(Value),           
    n_samples = n(),                       
    n_nonzero = sum(Value > 0)             
  ) %>%
  ungroup()
> summary_stats
# A tibble: 94 × 6
   Feature                Group non_zero_prop mean_abundance n_samples n_nonzero
   <chr>                  <chr>         <dbl>          <dbl>     <int>     <int>
 1 s__Agathobacter.recta… Anti…        2.86          0.0237         35         1
 2 s__Agathobacter.recta… No A…        0.0991        0.00319      1009         1
 3 s__Blautia.coccoides_… Anti…        5.71          0.0153         35         2
 4 s__Blautia.coccoides_… No A…        0.694         0.00245      1009         7
 5 s__Blautia.stercoris_… Anti…        2.86          0.0106         35         1
 6 s__Blautia.stercoris_… No A…       25.5           0.238        1009       257
 7 s__Blautia_A.caecimur… Anti…       14.3           1.06           35         5
 8 s__Blautia_A.caecimur… No A…        2.18          0.0117       1009        22
 9 s__Blautia_A.caecimur… Anti…       11.4           0.973          35         4
10 s__Blautia_A.caecimur… No A…        2.18          0.0159       1009        22


setwd("/data/project/2.ARG/3.result/9.antibiotic_usage_difference")
write.table(sig_results,"LA_sig_results.txt")
write.table(summary_stats,"LA_summary_stats.txt")
write.table(plot_data_long,"LA_plot_data_long.txt")


