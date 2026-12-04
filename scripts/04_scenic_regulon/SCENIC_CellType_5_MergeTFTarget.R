## Extract TF-target result from SCENIC, and organize into a more readable table

library(tidyverse)


## find all _reg.files
reg_files <- list.files("Result", pattern = "_reg\\.csv$", full.names = TRUE)


TF_Target_list <- lapply(reg_files, function(reg){
    # skip empty _reg.csv files (e.g., DNT)
    if (file.info(reg)$size == 0) return(NULL)

    # cell type
    ct <- basename(reg) %>% str_remove('_reg\\.csv$') %>% str_remove('Wholeblood_')
    
    # load _reg.csv files
    df <- read.csv(reg, skip = 1, header = TRUE, check.names = FALSE) # skipping the first row for duplication removal
    colnames(df)[1:2] <- c("TF", "MotifID") # Rename the first two unnamed columns
    df <- df %>% select(where(~ !all(is.na(.)))) # Remove unnecessary NA columns
    df <- df[-1,] # remove the 1st row of NA

    # Convert TF, Context, and TargetGenes into a dataframe
    TF_Target <- df %>% 
        select(TF, Context, TargetGenes) %>% mutate(TargetGenes = str_extract_all(df$TargetGenes, "\\(([^)]+)\\)")) %>%
        unnest(TargetGenes) %>%
        mutate(TargetGenes = str_remove_all(TargetGenes, "[()'\"]")) %>%  # Remove brackets & quotes
        separate(TargetGenes, into = c("TargetGene", "Coef"), sep = ", ", convert = TRUE) %>%  # Separate into columns
        mutate(Coef = as.numeric(Coef)) %>% # Ensure Coef is numeric
        mutate(CellType = ct) %>% # add cell type
        drop_na(Coef) %>%  # Remove rows where Coef is NA
        unique() %>% # remove duplicated rows
        group_by(CellType, TF) %>%
        arrange(desc(Coef))
    
    return(TF_Target)
})

## merge
TF_Target <- bind_rows(TF_Target_list)

# keep TF_target pairs with strong regulations
TF_Target_select <- TF_Target %>% filter(Coef > 0.1)

## write to tsv (without overwriting existing SCENIC_TFTarget_Select.tsv)
write_tsv(TF_Target_select, file = 'SCENIC_TFTarget_Select_All.tsv')