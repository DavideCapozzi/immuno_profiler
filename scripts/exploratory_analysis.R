# ==============================================================================
# SCRIPT: Immunotherapy Response Biomarker Discovery (PCA QC + PLS-DA)
# AUTHOR: Gemini (Statistical & Immunology Expert)
# VERSION: 2.0 (Includes Unsupervised QC)
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)    # Data manipulation
  library(readxl)       # Excel import
  library(ggpubr)       # Plotting
  library(rstatix)      # Statistics
  library(mixOmics)     # PCA & PLS-DA
  library(RColorBrewer) # Colors
})

# --- CONFIGURAZIONE UTENTE ---
INPUT_FILE <- "raw_data/dataset_pazienti.xlsx" 
OUTPUT_DIR <- "results_analysis_v2"

# Mappa qui i nomi esatti delle tue colonne Excel
COL_ID         <- "PatientID"        
COL_RESPONSE   <- "Response"         # R vs NR
COL_TRT        <- "Treatment"        # Immuno vs SOC
COL_TMB_LIQ    <- "TMB_Liquid_Class" # High vs Low
COL_TUMOR_TYPE <- "Tumor_Type"       # Melanoma, Lung, etc. (IMPORTANTE per QC)

# Elenco delle variabili categoriche da usare per colorare la PCA
# Aggiungi qui qualsiasi altra colonna clinica di interesse
VARS_TO_PLOT   <- c(COL_RESPONSE, COL_TMB_LIQ, COL_TUMOR_TYPE)

# ------------------------------------------------------------------------------
# 1. SETUP & IMPORT
# ------------------------------------------------------------------------------
dir.create(file.path(OUTPUT_DIR, "figures", "PCA_QC"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUTPUT_DIR, "tables"), recursive = TRUE, showWarnings = FALSE)

if(!file.exists(INPUT_FILE)) stop("Input file non trovato!")
raw_data <- read_excel(INPUT_FILE)

# Filtro: Solo Immunoterapia & Pazienti con Response nota
df_immuno <- raw_data %>%
  filter(!!sym(COL_TRT) %in% c("Immuno", "Immunotherapy", "IpiNivo")) %>%
  filter(!is.na(!!sym(COL_RESPONSE)))

# Separazione Dati: Molecolari (X) e Clinici (Y/Meta)
clinical_cols <- c(COL_ID, COL_RESPONSE, COL_TRT, COL_TMB_LIQ, COL_TUMOR_TYPE)
# Rileva colonne numeriche escludendo quelle cliniche note
X_raw <- df_immuno %>% select(-any_of(clinical_cols)) %>% select(where(is.numeric))
meta  <- df_immuno %>% select(any_of(clinical_cols))

# Preprocessing: Log Transformation (Log2(x+1))
# Gestisce scale diverse (es. 5 vs 3000) e riduce skewness
X_log <- log2(X_raw + 1)

cat(">> Dati caricati. N Pazienti:", nrow(X_log), "| N Molecole:", ncol(X_log), "\n")

# ------------------------------------------------------------------------------
# 2. UNSUPERVISED ANALYSIS: PCA (Il Controllo Qualità)
# ------------------------------------------------------------------------------
# Obiettivo: Vedere come si raggruppano i pazienti SENZA sapere chi è Responder.
# Serve a identificare Confounders (es. raggruppamento per Tipo Tumore).

pca_res <- pca(X_log, ncomp = 3, center = TRUE, scale = TRUE)

# Ciclo per generare un plot PCA per ogni variabile clinica di interesse
cat(">> Generazione PCA Plots...\n")

for(var in VARS_TO_PLOT) {
  # Controllo se la variabile esiste nei dati
  if(var %in% colnames(meta)) {
    
    # Creazione Plot
    # mixOmics ha funzioni plot proprietarie, ma usiamo ggplot sui variates per controllo totale
    pca_df <- as.data.frame(pca_res$variates$X)
    pca_df$Class <- as.factor(meta[[var]]) # Variabile da colorare
    
    p <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Class, fill = Class)) +
      geom_point(size = 3.5, alpha = 0.8, shape = 21, color = "white") + # Cerchi con bordo
      stat_ellipse(geom = "polygon", alpha = 0.1, level = 0.68, show.legend = FALSE) + 
      theme_bw() +
      scale_fill_brewer(palette = "Set1") +
      scale_color_brewer(palette = "Set1") +
      labs(title = paste("PCA: Colored by", var),
           subtitle = paste0("Expl. Var: PC1=", round(pca_res$prop_expl_var[1]*100,1), 
                             "%, PC2=", round(pca_res$prop_expl_var[2]*100,1), "%"),
           x = "Principal Component 1", y = "Principal Component 2")
    
    ggsave(file.path(OUTPUT_DIR, "figures", "PCA_QC", paste0("PCA_", var, ".png")), p, width = 6, height = 5)
  }
}

# Biplot (mostra quali molecole spingono i pazienti in certe direzioni)
png(file.path(OUTPUT_DIR, "figures", "PCA_QC", "PCA_Biplot_Loadings.png"), width = 2000, height = 2000, res = 300)
biplot(pca_res, group = meta[[COL_RESPONSE]], legend.title = "Response", 
       pch = 16, cex = 0.7) # Plot mixOmics nativo
dev.off()

# ------------------------------------------------------------------------------
# 3. SUPERVISED ANALYSIS: PLS-DA (Feature Selection)
# ------------------------------------------------------------------------------
# Obiettivo: Forzare la separazione tra R e NR per trovare i marker discriminanti.

Y <- factor(meta[[COL_RESPONSE]])
plsda_res <- plsda(X_log, Y, ncomp = 2)

# Calcolo VIP Scores (Importanza Variabile)
vip_val <- vip(plsda_res)
vip_df  <- data.frame(Molecule = rownames(vip_val), Max_VIP = apply(vip_val, 1, max)) %>%
  arrange(desc(Max_VIP))

# Salvataggio Tabella VIP
write_csv(vip_df, file.path(OUTPUT_DIR, "tables", "VIP_Scores_Ranked.csv"))

# Plot Top 15 VIP
top_15 <- vip_df$Molecule[1:min(15, nrow(vip_df))]
p_vip <- vip_df %>% filter(Molecule %in% top_15) %>%
  ggplot(aes(x = reorder(Molecule, Max_VIP), y = Max_VIP)) +
  geom_col(fill = "steelblue") +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red") + # Soglia significatività
  coord_flip() + theme_minimal() +
  labs(title = "Top Features (PLS-DA VIP)", x = "", y = "VIP Score")

ggsave(file.path(OUTPUT_DIR, "figures", "PLSDA_VIP_Top15.png"), p_vip, width = 5, height = 6)

# ------------------------------------------------------------------------------
# 4. INTEGRAZIONE CLINICA: Boxplots Stratificati
# ------------------------------------------------------------------------------
# Prendo la Top Feature e vedo come si comporta rispetto al TMB

top_feature <- top_15[1]
plot_data <- bind_cols(meta, X_log %>% select(all_of(top_feature)))

p_strat <- ggplot(plot_data, aes_string(x = COL_TMB_LIQ, y = top_feature, fill = COL_RESPONSE)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_point(position = position_jitterdodge(jitter.width = 0.2), alpha = 0.6) +
  theme_bw() +
  scale_fill_manual(values = c("NR" = "#E7B800", "R" = "#00AFBB")) +
  labs(title = paste("Validation:", top_feature, "stratified by TMB"),
       subtitle = "Checking independence from TMB status")

ggsave(file.path(OUTPUT_DIR, "figures", paste0("Boxplot_Stratified_", top_feature, ".png")), p_strat, width = 6, height = 5)

cat(">> Analisi Completata. Controlla la cartella:", OUTPUT_DIR, "\n")
