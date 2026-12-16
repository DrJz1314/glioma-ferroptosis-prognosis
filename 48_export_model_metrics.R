# 48_export_model_metrics.R
# Export canonical training-model metrics from the frozen model object so that
# ALL downstream manifests/documents cite one file.
m <- readRDS("results/model/cox_model.rds")
out <- data.frame(
  n_train = m$n_train,
  events = m$events,
  cindex = m$cindex,
  AUC_12m = m$auc[1],
  AUC_36m = m$auc[2],
  AUC_60m = m$auc[3],
  cut_off_six_gene = m$cut_off,
  genes = paste(m$genes, collapse = ";"),
  stringsAsFactors = FALSE
)
write.csv(out, "results/tables/model_metrics.csv", row.names = FALSE)
cat("written results/tables/model_metrics.csv\n")
