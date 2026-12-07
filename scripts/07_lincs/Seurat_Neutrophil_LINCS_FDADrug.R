## find LINCS drugs is FDA approved or not

library(tidyverse)

FDA_drugs <- read_tsv('LINCS/FDADrug/Products.txt')

##################################################### function
filter_LINCS_FDA <- function(LINCS_res, FDA_drugs, mode = c("up", "down")) {

  ## to upper
  FDA_names <- unique(c(
    toupper(FDA_drugs$DrugName),
    toupper(FDA_drugs$ActiveIngredient)
  ))
  
  LINCS_res$pert_iname <- toupper(LINCS_res$pert_iname)
  
  ## direction targeting
  if (mode == "up") {
    LINCS_res_sig <- LINCS_res %>%
      arrange(NES) %>%
      filter(NES < 0)
  }
  
  if (mode == "down") {
    LINCS_res_sig <- LINCS_res %>%
      arrange(desc(NES)) %>%
      filter(NES > 0)
  }

  ## FDA
  FDA_hits <- LINCS_res_sig %>%
    mutate(FDA = ifelse(
      pert_iname %in% FDA_names,
      "Approved",
      "not Approved"
    ))

  return(FDA_hits)
}



##################################################### 1. Neutrophil scDEG (minSize = 5, noRibo)
Neu_minsize5_noRibo_up <- filter_LINCS_FDA(LINCS_Neu_up, FDA_drugs = FDA_drugs, mode = "up")
Neu_minsize5_noRibo_down <- filter_LINCS_FDA(LINCS_Neu_down, FDA_drugs = FDA_drugs, mode = "down")

## compounds
dim(Neu_minsize5_noRibo_up %>% filter(padj < 0.05, NES<0, pert_type=='trt_cp', !startsWith(pert_iname, 'BRD'))) # 526-->59 compounds
Neu_minsize5_noRibo_up %>% filter(FDA=='Approved')
