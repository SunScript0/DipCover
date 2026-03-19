library(tidyverse)
library(Biostrings)
library(data.table)
library(patchwork)
library(readxl)
library(locfit)
library(mltools)
library(pROC)
library(slider)

setwd("/scratch/fmorandi/internal/DipCover")

source("./dipcover_functions.R")

#### PLOTTING SETTINGS #####

theme_set(theme_light())

w = 174 # mm
h = 230
w_in = w*0.0393701
h_in = h*0.0393701

ccodes = c(
  "dark_blue" = "#003A6C",
  "blue" = "#00729E",
  "light_blue" = "#009CC0",
  "gray" = "#6C5E6B",
  "light_yellow" =  "#FFDC86",
  "light_orange" = "#FDC390",
  "orange" =  "#FC936B",
  "red" = "#F65653"
)
ccodes_no_gray = ccodes[-c(4)]
barplot(rep(1, length(ccodes)),
        col = ccodes,
        border = NA,
        axes = FALSE)
barplot(rep(1, length(ccodes_no_gray)),
        col = ccodes_no_gray,
        border = NA,
        axes = FALSE)

#### LOAD DATA ####

##### Known mod annotation #####

# === Version from Taoka ===
known_sites_taoka = read.table("./references/Homo-sapiens_known_sites.tsv", header=T, fill=T, sep="\t") %>%
  dplyr::filter(!exclude)
# Individual mod labels
known_sites_taoka$mod_2pO = grepl("(A|G|U|C|Psi)m", known_sites_taoka$identity)
known_sites_taoka$mod_psi = grepl("^P", known_sites_taoka$identity)
known_sites_taoka$mod_metBase = grepl("^m", known_sites_taoka$identity)
known_sites_taoka$mod_metAc = grepl("^ac", known_sites_taoka$identity)
known_sites_taoka$mod_any = as.logical(known_sites_taoka$mod_2pO + known_sites_taoka$mod_psi + known_sites_taoka$mod_metBase + known_sites_taoka$mod_metAc)
# Unmod base already in source file
table(known_sites_taoka$letter)

# Prior probability of 2'-O-Me given a U is modified
p_prior_U_2pO = sum(known_sites_taoka$letter == "T" & known_sites_taoka$mod_2pO) / sum(known_sites_taoka$letter == "T")

##### Sequences #####

seqs = rms_load_seqs("./references/Homo-sapiens2.fa")

##### Check ref-annotation agreement #####

check_taoka = merge(seqs, known_sites_taoka, by=c("seq", "pos"), suffix=c("_my_ref", "_taoka")) %>%
  arrange(seq, pos) %>%
  mutate(ok = letter_my_ref == letter_taoka) %>%
  dplyr::select(-starts_with("mod")) %>%
  relocate(letter_taoka, .after = letter_my_ref) %>%
  dplyr::rename(identity_taoka = identity)

table(check_taoka$seq, check_taoka$ok)

# If there are mismatches, remove from annotation (Now just removed when loading annotation in the first place)
known_sites_taoka = check_taoka %>%
  dplyr::filter(ok) %>%
  dplyr::select(seq, pos) %>%
  merge(., known_sites_taoka) %>%
  arrange(seq, pos)

rm(check_taoka)

##### Coverage #####

covs5p = rms_load_coverage("./pipeline_out/human/09_coverage/", "./references/Homo-sapiens2.fa", pattern = "(.*)_5p.hist")

##### Psi null #####

psi_null = read.csv("./psi_null.csv")

#### LIMITATIONS OF CURRENT METHODS ####

##### Baseline drift #####

# Window of 13 (6+1+6)
posi = 683
view_d = 10
d = 6
tmp=covs5p$ERR2103471$cov %>%
  dplyr::filter(seq=="18S", pos>=posi-d, pos <= posi+d) %>%
  mutate(mean_cov = mean(raw)) %>%
  mutate(resid = raw - mean_cov) %>%
  mutate(zscore = resid / sd(resid))
tmp = covs5p$ERR2103471$cov %>%
  dplyr::filter(seq=="18S", pos>=posi-view_d, pos <= posi+view_d)%>%
  merge(tmp, ., all=T) %>%
  merge(., known_sites_taoka, all.x=T)
p1 = ggplot(tmp, aes(pos, raw, fill=zscore))+
  geom_col(width=1, color="black")+
  geom_line(aes(y=mean_cov), linewidth = 1)+
  geom_segment(aes(xend=pos, y=mean_cov, yend=raw), linetype="dashed")+
  scale_x_continuous(expand=expansion(0.01))+
  scale_fill_distiller(palette="RdBu", rescaler = ~ scales::rescale_mid(.x, mid = 0), na.value = "#aaaaaa")+
  labs(x="Position", y="Coverage", fill = "z-score")+
  theme(legend.key.size = unit(0.75, 'cm'))

# Window of 5 (2+1+2)
posi = 683
view_d = 10
d = 2
tmp=covs5p$ERR2103471$cov %>%
  dplyr::filter(seq=="18S", pos>=posi-d, pos <= posi+d) %>%
  mutate(mean_cov = mean(raw)) %>%
  mutate(resid = raw - mean_cov) %>%
  mutate(zscore = resid / sd(resid))
tmp = covs5p$ERR2103471$cov %>%
  dplyr::filter(seq=="18S", pos>=posi-view_d, pos <= posi+view_d)%>%
  merge(tmp, ., all=T) %>%
  merge(., known_sites_taoka, all.x=T)
p2 = ggplot(tmp, aes(pos, raw, fill=zscore))+
  geom_col(width=1, color="black")+
  geom_line(aes(y=mean_cov), linewidth = 1)+
  geom_segment(aes(xend=pos, y=mean_cov, yend=raw), linetype="dashed")+
  scale_x_continuous(expand=expansion(0.01))+
  scale_fill_distiller(palette="RdBu", rescaler = ~ scales::rescale_mid(.x, mid = 0), na.value = "#aaaaaa")+
  labs(x="Position", y="Coverage", fill = "z-score")+
  theme(legend.key.size = unit(0.75, 'cm'))

ggsave(plot=p1, "./results_paper/limitations_drift_w6.pdf", width = 0.5*w_in, height=0.3*h_in)
ggsave(plot=p2, "./results_paper/limitations_drift_w2.pdf", width = 0.5*w_in, height=0.3*h_in)

##### Adjacent mods #####

# ScoreMEAN (ScoreMAX is very similar)
posi = 2364
view_d = 10
d = 2
tmp2 = read.table(sprintf("./results_pichot_w%d/ERR3697215/Treatment_ERR3697215_28S.csv", d), header=T) %>%
  dplyr::rename(pos = position, cov = counts, scoreMEAN = mean, scoreMAX = max)%>%
  mutate(scoreMEAN = pmax(scoreMEAN, 0), scoreMAX = pmax(scoreMAX, 0)) %>%
  dplyr::filter(pos>posi-view_d, pos < posi+view_d) 
p3 = ggplot(tmp2, aes(pos, log1p(cov), fill=scoreMEAN))+
  geom_col(width=1, color="black")+
  scale_x_continuous(expand=expansion(0.01))+
  scale_y_continuous(expand=expansion(mult=c(0.05, 0.25)))+
  scale_fill_distiller(palette="RdBu", rescaler = ~ scales::rescale_mid(.x, mid = 0), na.value = "#aaaaaa")+
  labs(x="Position", y="ln(1+Coverage)", fill = "ScoreMEAN")+
  theme(legend.key.size = unit(0.75, 'cm'))

posi = 2364
view_d = 10
d = 6
tmp=covs5p$ERR3697215$cov %>%
  dplyr::filter(seq=="28S", pos>=posi-d, pos <= posi+d) %>%
  mutate(mean_cov = mean(raw)) %>%
  mutate(resid = raw - mean_cov) %>%
  mutate(zscore = resid / sd(resid))
tmp = covs5p$ERR3697215$cov %>%
  dplyr::filter(seq=="28S", pos>=posi-view_d, pos <= posi+view_d)%>%
  merge(tmp, ., all=T) %>%
  merge(., known_sites_taoka, all.x=T)
p4 = ggplot(tmp, aes(pos, raw, fill=zscore))+
  geom_col(width=1, color="black")+
  geom_line(aes(y=mean_cov), linewidth = 1)+
  geom_segment(aes(xend=pos, y=mean_cov, yend=raw), linetype="dashed")+
  scale_x_continuous(expand=expansion(0.01))+
  scale_fill_distiller(palette="RdBu", rescaler = ~ scales::rescale_mid(.x, mid = 0), na.value = "#aaaaaa")+
  labs(x="Position", y="Coverage", fill = "z-score")+
  theme(legend.key.size = unit(0.75, 'cm'))

ggsave(plot=p3, "./results_paper/limitations_adjacent_scoreMEAN.pdf", width = 0.5*w_in, height=0.3*h_in)
ggsave(plot=p4, "./results_paper/limitations_adjacent_zscore.pdf", width = 0.5*w_in, height=0.3*h_in)

##### Figure #####

p1+p2+p3+p4+plot_layout(nrow = 2)
ggsave("./results_paper/figure_limitations.pdf", width = 1*w_in, height=0.6*h_in)

#### PARAMETER SELECTION ####

##### Illustrative plots #####

###### Scale C ######

data = covs5p$ERR2103471
data1 = rms_normalize(data, 1)
data2 = rms_normalize(data, 10)
data3 = rms_normalize(data, 100)

tmp = rbind(
  data3$cov %>%
    mutate(C = 100),
  data2$cov %>%
    mutate(C = 10),
  data1$cov %>%
    mutate(C = 1))
p1=tmp %>%
  dplyr::filter(seq == "18S", pos>1250, pos<1400) %>%
  mutate(C = factor(C)) %>%
  ggplot(., aes(pos, norm, fill=C))+
  geom_col(position = "identity", alpha = 1, width=1)+
  scale_x_continuous(expand=expansion(0))+
  scale_y_continuous(expand=expansion(mult = c(0, 0.1)))+
  scale_fill_manual(values=unname(ccodes[c("red", "light_orange", "blue")]))
p2=tmp %>%
  dplyr::filter(seq == "18S", pos>1250, pos<1400) %>%
  mutate(C = factor(C)) %>%
  ggplot(., aes(pos, norm, fill=C))+
  geom_col(position = "identity", alpha = 1, width=1)+
  facet_grid(cols=vars(C))+
  scale_x_continuous(expand=expansion(0))+
  scale_y_continuous(expand=expansion(mult = c(0, 0.1)))+
  scale_fill_manual(values=unname(ccodes[c("red", "light_orange", "blue")]))
p3=tmp %>%
  mutate(C = factor(C)) %>%
  ggplot(., aes(norm, fill=C))+
  geom_density(alpha=0.5)+
  scale_x_continuous(expand=expansion(0))+
  scale_y_continuous(expand=expansion(mult = c(0, 0.1)))+
  scale_fill_manual(values=unname(ccodes[c("red", "light_orange", "blue")]))+
  guides(fill="none")
p1+p3+plot_layout(guides="collect", widths=c(1,1))
p2+p3+plot_layout(guides="collect", widths=c(2,1))

ggsave(plot=p1, "./results_paper/optim_C_profile_v1.pdf", width = 0.5*w_in, height=0.3*h_in)
ggsave(plot=p2, "./results_paper/optim_C_profile_v2.pdf", width = 0.5*w_in, height=0.3*h_in)
ggsave(plot=p3, "./results_paper/optim_C_desity.pdf", width = 0.5*w_in, height=0.3*h_in)

###### Baseline window and degree ######

data = covs5p$ERR2103471
data = rms_normalize(data, 10)
data1 = rms_fit_baseline(data, w_size = 5, degree = 1, kernel="tria")
data2 = rms_fit_baseline(data, w_size = 9, degree = 1, kernel="tria")
data3 = rms_fit_baseline(data, w_size = 13, degree = 1, kernel="tria")
data4 = rms_fit_baseline(data, w_size = 5, degree = 2, kernel="tria")
data5 = rms_fit_baseline(data, w_size = 9, degree = 2, kernel="tria")
data6 = rms_fit_baseline(data, w_size = 13, degree = 2, kernel="tria")

tmp1 = data1$cov %>%
  dplyr::filter(seq == "18S", pos>1250, pos<1350)
tmp2 = rbind(
  data1$cov %>%
    mutate(w_size = 5, degree = 1),
  data2$cov %>%
    mutate(w_size = 9, degree = 1),
  data3$cov %>%
    mutate(w_size = 13, degree = 1),
  data4$cov %>%
    mutate(w_size = 5, degree = 2),
  data5$cov %>%
    mutate(w_size = 9, degree = 2),
  data6$cov %>%
    mutate(w_size = 13, degree = 2))%>%
  dplyr::filter(seq == "18S", pos>1250, pos<1350)%>%
  mutate(params = sprintf("window = %d, degree = %d", w_size, degree))

p4 = tmp2  %>%
  dplyr::filter(degree == 1) %>%
  mutate(params = factor(params, levels=c("window = 5, degree = 1", "window = 9, degree = 1", "window = 13, degree = 1"))) %>%
  ggplot(.)+
  geom_col(data=tmp1, aes(pos, norm), position = "identity", alpha = 1, width=1, fill=ccodes["gray"])+
  geom_line(aes(pos, baseline, color=params), linewidth=1)+
  scale_x_continuous(expand=expansion(0))+
  scale_y_continuous(expand=expansion(mult = c(0, 0.1)))+
  scale_color_manual(values=unname(ccodes[c("red", "light_orange", "light_blue")]))+
  theme(legend.position = "bottom",
        legend.direction = "vertical")

p5 = tmp2  %>%
  dplyr::filter(w_size==13) %>%
  mutate(params = factor(params, levels=c("window = 13, degree = 1", "window = 13, degree = 2"))) %>%
  ggplot(.)+
  geom_col(data=tmp1, aes(pos, norm), position = "identity", alpha = 1, width=1, fill=ccodes["gray"])+
  geom_line(aes(pos, baseline, color=params), linewidth=1)+
  scale_x_continuous(expand=expansion(0))+
  scale_y_continuous(expand=expansion(mult = c(0, 0.1)))+
  scale_color_manual(values=unname(ccodes[c("red", "light_blue")]))+
  theme(legend.position = "bottom",
        legend.direction = "vertical")

ggsave(plot=p4, "./results_paper/optim_baseline_window.pdf", width = 0.75*w_in, height=0.4*h_in)
ggsave(plot=p5, "./results_paper/optim_baseline_degree.pdf", width = 0.75*w_in, height=0.375*h_in)

##### Grid search #####

# # Vars to optimize: scaleC, baseline_window, baseline_degree
# optim_results = list(
#   "sname" = c(),
#   "C" = c(),
#   "baseline_window" = c(),
#   "baseline_degree" = c(),
#   "ROC_AUC_2pO" = c(),
#   "ROC_AUC_psi" = c(),
#   "ROC_AUC_any" = c()
# )
# for (sname in names(covs5p)) {
#   for (C in c(1,10,100)) {
#     for (baseline_degree in c(1,2)) {
#       for (baseline_window in seq(5, 21, 2)) {
#         data = covs5p[[sname]]
#         data = rms_detection_pipeline(data, scaleC=C, baseline_window=baseline_window, baseline_degree=baseline_degree)
#         data = rms_evaluate(data, known_sites_taoka, c("2pO", "psi", "any"))
#         optim_results$sname = c(optim_results$sname, sname)
#         optim_results$C = c(optim_results$C, C)
#         optim_results$baseline_window = c(optim_results$baseline_window, baseline_window)
#         optim_results$baseline_degree = c(optim_results$baseline_degree, baseline_degree)
#         optim_results$ROC_AUC_2pO = c(optim_results$ROC_AUC_2pO, data$ROC_AUC_2pO)
#         optim_results$ROC_AUC_psi = c(optim_results$ROC_AUC_psi, data$ROC_AUC_psi)
#         optim_results$ROC_AUC_any = c(optim_results$ROC_AUC_any, data$ROC_AUC_any)
#       }
#     }
#   }
# }
# optim_results = data.frame(optim_results)
# write.csv(optim_results, "./results_paper/optim_results.csv", row.names = F)

optim_results = read.csv("./results_paper/optim_results.csv")

p6=optim_results %>%
  dplyr::filter(!sname %in% c("ERR3607376", "ERR3607377")) %>%
  ggplot(.)+
  geom_boxplot(aes(as.factor(baseline_window), ROC_AUC_2pO, fill=as.factor(baseline_degree)))+
  geom_smooth(aes(as.numeric(as.factor(baseline_window)), ROC_AUC_2pO, color=as.factor(baseline_degree)), se=F)+
  facet_grid(cols=vars(C))+
  scale_color_manual(values=unname(ccodes[c("red", "dark_blue")]))+
  scale_fill_manual(values=unname(ccodes[c("orange", "light_blue")]))+
  labs(x="Window size", y = "ROC AUC", fill="Degree", color="Degree")
ggsave(plot = p6, "./results_paper/optim_grid_search.pdf", width = 1.05*w_in, height=0.3*h_in)

##### Figure #####

(p1+p3+plot_layout(guides="collect")) / (p4+p5) / p6
ggsave("./results_paper/figure_optim.pdf", width = 1*w_in, height=1*h_in)

#### ASSUMPTIONS AND DIAGNOSTICS ####

##### Autocorrelation part 1 #####

w_sizes=c(9, 21, 31)

data = list(
  "cov" = covs5p$ERR2103471$cov %>%
    dplyr::filter(seq == "18S"))
data = rms_normalize(data, 10)
data1 = rms_fit_baseline(data, w_size = w_sizes[1], degree = 1, kernel="tria")
data2 = rms_fit_baseline(data, w_size = w_sizes[2], degree = 1, kernel="tria")
data3 = rms_fit_baseline(data, w_size = w_sizes[3], degree = 1, kernel="tria")

acf0 = acf(data1$cov$norm, plot=F, lag.max=10)
acf1 = acf(data1$cov$resid, plot=F, lag.max=10)
acf2 = acf(data2$cov$resid, plot=F, lag.max=10)
acf3 = acf(data3$cov$resid, plot=F, lag.max=10)

tmp = rbind(
  data.frame("offset" = acf0$lag,  "acf" = acf0$acf, "label" = "Norm. coverage"),
  data.frame("offset" = acf3$lag,  "acf" = acf3$acf, "label" = sprintf("Residuals, w = %d", w_sizes[3])),
  data.frame("offset" = acf2$lag,  "acf" = acf2$acf, "label" = sprintf("Residuals, w = %d", w_sizes[2])),
  data.frame("offset" = acf1$lag,  "acf" = acf1$acf, "label" = sprintf("Residuals, w = %d", w_sizes[1]))
) %>%
  mutate(label = factor(label, levels=unique(label)))

p1=ggplot(tmp, aes(offset, acf, fill=label))+
  geom_bar(stat="identity", position="dodge")+
  scale_fill_manual(values=unname(ccodes[c("red", "orange", "light_blue", "blue")]))+
  labs(x="Distance", y="Autocorrelation", fill="")
ggsave(plot=p1, "./results_paper/diagnostics_acf1.pdf", width = 0.7*w_in, height=0.3*h_in)

##### Autocorrelation part 2 #####

w_sizes=seq(5, 31, 4)

autocor_results = list(
  "sname" = c(),
  "baseline_window" = c(),
  "baseline_degree" = c(),
  "ROC_AUC_2pO" = c(),
  "ACF_AUC" = c()
)
for (sname in names(covs5p)) {
  for (baseline_degree in c(1)) {
    for (baseline_window in w_sizes) {
      data = covs5p[[sname]]
      data = rms_detection_pipeline(data, scaleC=10, baseline_window=baseline_window, baseline_degree=baseline_degree)
      data = rms_evaluate(data, known_sites_taoka, c("2pO", "psi", "any"))
      autocor_results$sname = c(autocor_results$sname, sname)
      autocor_results$baseline_window = c(autocor_results$baseline_window, baseline_window)
      autocor_results$baseline_degree = c(autocor_results$baseline_degree, baseline_degree)
      autocor_results$ROC_AUC_2pO = c(autocor_results$ROC_AUC_2pO, data$ROC_AUC_2pO)
      
      acf_auc = sum(abs(acf(data$cov[data$cov$seq == "28S", "resid"])$acf))
      autocor_results$ACF_AUC = c(autocor_results$ACF_AUC, acf_auc)
    }
  }
}
autocor_results = data.frame(autocor_results)
p2=autocor_results %>%
  dplyr::filter(!sname %in% c("ERR3607376", "ERR3607377")) %>%
  ggplot(., aes(ACF_AUC, ROC_AUC_2pO, color=sname))+
  geom_point()+
  geom_smooth(se=F)+
  scale_color_manual(values=unname(rep(ccodes, 4)))+
  guides(color=F)
ggsave(plot=p2, "./results_paper/diagnostics_acf2.pdf", width = 0.45*w_in, height=0.25*h_in)
summary(lm(ROC_AUC_2pO~ACF_AUC+sname, data=autocor_results))

##### Position independence #####

data = list("cov" = covs5p$ERR2103471$cov)
data = rms_detection_pipeline(data, scaleC=10, baseline_window=9, baseline_degree=1)
data = rms_evaluate(data, known_sites_taoka, c("2pO", "psi"))

all.equal(data$cov$seq, data$eval_df$seq)
all.equal(data$cov$pos, data$eval_df$pos)
all.equal(data$cov$raw, data$eval_df$raw)

p3 = rms_diagnostics_pos_independence(
  data, 
  ignore = !is.na(data$eval_df$mod_any), # Filtering out mod sites for plotting since we know them. In most cases this wont be possible
  transcript = "18S")$plot
ggsave(plot=p3, "./results_paper/diagnostics_pos_independence.pdf", width = 0.5*w_in, height=0.3*h_in)

##### Baseline independence #####

p4 = rms_diagnostics_baseline_independence(
  data, 
  ignore = !is.na(data$eval_df$mod_any), # Filtering out mod sites for plotting since we know them. In most cases this wont be possible
  transcript = "18S")$plot
ggsave(plot=p4, "./results_paper/diagnostics_mean_independence.pdf", width = 0.5*w_in, height=0.3*h_in)

##### Symmetry #####

p5 = rms_diagnostics_symmetry(
  data, 
  ignore = !is.na(data$eval_df$mod_any),
  transcript = "28S")$plot
ggsave(plot=p5, "./results_paper/diagnostics_symmetry.pdf", width = 0.5*w_in, height=0.3*h_in)

##### Transcript compatibility #####

p6 = rms_diagnostics_transcripts(data)$plot+
  scale_color_manual(values=unname(ccodes[c("blue", "light_orange", "red")]))
p6
ggsave(plot=p6, "./results_paper/diagnostics_transcripts.pdf", width = 0.5*w_in, height=0.3*h_in)

##### Figure #####

((p1|p2) / (p3|p4) / (p5|p6)) + plot_layout(heights=c(3,4,2))
ggsave("./results_paper/figure_diagnostics2.pdf", width = 0.95*w_in, height=1*h_in)

##### Use example #####

data = covs5p$ERR2103471
data = rms_detection_pipeline(data)

# === ACF ===
diag = rms_diagnostics_acf(data, "18S")

# === POS INDEPENDENCE ===
diag = rms_diagnostics_pos_independence(data, "18S")

# === MEAN INDEPENDENCE ===
diag = rms_diagnostics_baseline_independence(data, "18S")

# === SYMMETRY ===
diag = rms_diagnostics_symmetry(data, "18S")

# === TRANSCRIPT COMPATIBILITY ===
diag = rms_diagnostics_transcripts(data)

#### BENCHMARK ####

##### Run optimum #####

# Full one command DipCover run
results = dip_cover(covs5p, scaleC=10, baseline_window=9, baseline_degree=1, cdf_psi = psi_null)
quants = results$quants
results = results$dataset

eval_mine = list(
  "sname" = c(),
  "ROC_AUC_2pO" = c(),
  "ROC_AUC_psi" = c(),
  "ROC_AUC_any" = c()
)

for (sname in names(results)) {
  results[[sname]] = rms_evaluate(results[[sname]], known_sites_taoka, c("2pO", "psi", "any"))
  eval_mine$sname = c(eval_mine$sname, sname)
  eval_mine$ROC_AUC_2pO = c(eval_mine$ROC_AUC_2pO, results[[sname]]$ROC_AUC_2pO)
  eval_mine$ROC_AUC_psi = c(eval_mine$ROC_AUC_psi, results[[sname]]$ROC_AUC_psi)
  eval_mine$ROC_AUC_any = c(eval_mine$ROC_AUC_any, results[[sname]]$ROC_AUC_any)
}
eval_mine = data.frame(eval_mine)

##### Load Pichot #####

eval_pichot = list(
  "sname" = c(),
  "ROC_AUC_mean" = c(),
  "ROC_AUC_max" = c(),
  "ROC_AUC_A" = c(),
  "ROC_AUC_B" = c(),
  "ROC_AUC_C" = c()
)

dirs_pichot = dir("./results_pichot_w2/")
for (d in dirs_pichot) {
  res = rbind(
    read.table(sprintf("./results_pichot_w2/%s/Treatment_%s_18S.csv", d, d), header=T) %>%
      mutate(seq = "18S"),
    read.table(sprintf("./results_pichot_w2/%s/Treatment_%s_28S.csv", d, d), header=T) %>%
      mutate(seq = "28S"),
    read.table(sprintf("./results_pichot_w2/%s/Treatment_%s_5.8S.csv", d, d), header=T) %>%
      mutate(seq = "5.8S"))
  res = merge(res, known_sites_taoka, by.x=c("seq", "position"), by.y=c("seq", "pos"))
  
  labs_2pO = res$mod_2pO & !is.na(res$identity)
  eval_pichot$sname = c(eval_pichot$sname, d)
  eval_pichot$ROC_AUC_mean = c(eval_pichot$ROC_AUC_mean, mltools::auc_roc(res$mean, labs_2pO))
  eval_pichot$ROC_AUC_max = c(eval_pichot$ROC_AUC_max, mltools::auc_roc(res$max, labs_2pO))
  eval_pichot$ROC_AUC_A = c(eval_pichot$ROC_AUC_A, mltools::auc_roc(res$scoreA, labs_2pO))
  eval_pichot$ROC_AUC_B = c(eval_pichot$ROC_AUC_B, mltools::auc_roc(res$scoreB, labs_2pO))
  eval_pichot$ROC_AUC_C = c(eval_pichot$ROC_AUC_C, mltools::auc_roc(res$scoreB, labs_2pO))
}
eval_pichot = data.frame(eval_pichot)

##### Pval aggregation #####

# This was removed: p values combined with fisher's method do improve ROC AUC 
# for weaker datasets, but they are grossly miscalibrated because p values 
# from individual samples are not independent

# dataset = substr(names(results), 1, 8) # Crude way to know dataset of origin, since samples in the same dataset have similar ERR ids
# dataset_groups = split(names(results), dataset)
# dataset_pvals = list()
# 
# labels = !is.na(results$ERR2103471$eval_df$mod_2pO) & results$ERR2103471$eval_df$mod_2pO
# pcomb_aucs = c()
# for (dname in names(dataset_groups)) {
#   res = results[names(results) %in% dataset_groups[[dname]]]
#   pcomb = rms_combine_pvals(res)
#   pcomb_aucs[dname] = mltools::auc_roc(-pcomb$pval, labels)
# }

##### Figure #####

eval_comp = eval_mine %>%
  dplyr::select(sname, ROC_AUC_2pO) %>%
  merge(., eval_pichot, by=c("sname")) %>%
  pivot_longer(cols=starts_with("ROC"), names_to="score", values_to = "ROC_AUC") %>%
  mutate(score = str_replace(score, "ROC_AUC_", "Score")) %>%
  mutate(score = fct_recode(score, "DipCover"="Score2pO", "ScoreMEAN" = "Scoremean", "ScoreMAX" = "Scoremax"))%>%
  mutate(score = factor(score, c("ScoreA", "ScoreB", "ScoreC", "ScoreMEAN", "ScoreMAX", "DipCover")))

p_benchmark = ggplot(eval_comp, aes(score, ROC_AUC, fill=score))+
  geom_boxplot(outliers=F)+
  geom_jitter(width=0.2, size=0.5)+
  # geom_line(data=tmp, aes(score, ROC_AUC, group=sname), color="gray")+
  scale_fill_manual(values=rev(unname(ccodes_no_gray)))+
  theme(axis.title.x=element_blank())
p_benchmark
ggsave("./results_paper/benchmark_taoka.pdf", width=0.586*w_in, height = 0.235*h_in)

# eval_comp %>%
#   dplyr::filter(!sname %in% c("ERR3607376", "ERR3607377")) %>%
#   ggplot(., aes(score, ROC_AUC, fill=score))+
#   geom_boxplot(outliers=F)+
#   geom_jitter(width=0.2, size=0.5)+
#   # geom_line(data=tmp, aes(score, ROC_AUC, group=sname), color="gray")+
#   scale_fill_manual(values=rev(unname(ccodes_no_gray)))+
#   theme(axis.title.x=element_blank())
# ggsave("./results_paper/benchmark_taoka_no_bad_samp.pdf", width=0.8*w_in, height = 0.4*h_in)

#### ACCOUNTING FOR PSEU ####

##### Exploration #####

results_flat = data.frame()
for(sname in names(results)) {
  results_flat = rbind(
    results_flat,
    results[[sname]]$eval_df %>%
      mutate(sname = sname)
  )
}
results_flat$mod = "None"
# Warning: Psim exist. Ill have 2pO take priority
results_flat[!is.na(results_flat$mod_psi) & results_flat$mod_psi, "mod"] = "Psi" 
results_flat[!is.na(results_flat$mod_2pO) & results_flat$mod_2pO, "mod"] = "2pO"
results_flat$mod = factor(results_flat$mod, levels=c("None", "Psi", "2pO"))

results_flat_T = results_flat %>%
  dplyr::filter(letter == "T")
results_flat_T_mod = results_flat_T %>%
  dplyr::filter(mod != "None") %>%
  dplyr::filter(pval < 0.2)

p1 = ggplot(results_flat_T, aes(zscore, fill=mod))+
  geom_density(alpha=0.5)+
  scale_y_continuous(expand=expansion(mult=c(0, 0.1)))+
  scale_fill_manual(values=unname(ccodes[c("gray", "red", "blue")]))

##### Psi null #####

# Note: i tried fitting as a gaussian to keep it simple, but 
# it does not match that well. I will need to use a smoothed empirical

psi_zscores = results_flat_T[results_flat_T$mod == "Psi", "zscore"]
psi_dens = density(psi_zscores, bw=0.3, n=128)
cdf_smooth = data.frame(
  "zscore" = psi_dens$x,
  "p" = cumsum(psi_dens$y) / sum(psi_dens$y)
)
hist(psi_zscores, prob = TRUE, col = "lightgray", border = "white", main = "Histogram + KDE",
     xlab = "x", breaks=100)
lines(psi_dens$x, psi_dens$y, col = "red", lwd = 2)
# write.csv(cdf_smooth, "./psi_null.csv", quote=F, row.names = F)

##### Evaluation #####

### === Exploration === ###

ggplot(results_flat_T, aes(-log10(pval), -log10(p_psi), color=mod))+
  geom_point()+
  geom_abline(slope=1, intercept=0)

mltools::auc_roc(-log10(results_flat_T$pval), results_flat_T$mod == "2pO")
mltools::auc_roc(-log10(results_flat_T$pval2), results_flat_T$mod == "2pO")

results_flat_T %>%
  group_by(sname) %>%
  summarize(raw = mltools::auc_roc(-log10(pval), mod == "2pO"),
            crct = mltools::auc_roc(-log10(pval2), mod == "2pO")) %>%
  pivot_longer(cols=-c("sname"), names_to = "pval", values_to="ROC_AUC") %>%
  group_by(pval) %>%
  summarize(mean(ROC_AUC), sd(ROC_AUC))

### === Precision alpha sweep === ###

alpha_sweep_precision = data.frame()
for (alpha in seq(0, 0.05, 0.0002)) {
  alpha_sweep_precision[nrow(alpha_sweep_precision)+1, "alpha"] = alpha
  for (this_pval in c("pval", "pval2", "padj", "padj2", "p_psi", "padj_psi")) {
    alpha_sweep_precision[nrow(alpha_sweep_precision), paste0("n2pO_by_", this_pval)] = sum(results_flat_T[[this_pval]] < alpha & results_flat_T$mod == "2pO")
    alpha_sweep_precision[nrow(alpha_sweep_precision), paste0("nPsi_by_", this_pval)] = sum(results_flat_T[[this_pval]] < alpha & results_flat_T$mod == "Psi")
    alpha_sweep_precision[nrow(alpha_sweep_precision), paste0("nUnm_by_", this_pval)] = sum(results_flat_T[[this_pval]] < alpha & results_flat_T$mod == "None")
    alpha_sweep_precision[nrow(alpha_sweep_precision), paste0("n_by_", this_pval)] = sum(results_flat_T[[this_pval]] < alpha)
  }
}

alpha_sweep_precision[, c("p2pO_by_pval", "pPsi_by_pval", "pUnm_by_pval")] = alpha_sweep_precision[, c("n2pO_by_pval", "nPsi_by_pval", "nUnm_by_pval")] / alpha_sweep_precision$n_by_pval
alpha_sweep_precision[, c("p2pO_by_pval2", "pPsi_by_pval2", "pUnm_by_pval2")] = alpha_sweep_precision[, c("n2pO_by_pval2", "nPsi_by_pval2", "nUnm_by_pval2")] / alpha_sweep_precision$n_by_pval2
alpha_sweep_precision[, c("p2pO_by_padj", "pPsi_by_padj", "pUnm_by_padj")] = alpha_sweep_precision[, c("n2pO_by_padj", "nPsi_by_padj", "nUnm_by_padj")] / alpha_sweep_precision$n_by_padj
alpha_sweep_precision[, c("p2pO_by_padj2", "pPsi_by_padj2", "pUnm_by_padj2")] = alpha_sweep_precision[, c("n2pO_by_padj2", "nPsi_by_padj2", "nUnm_by_padj2")] / alpha_sweep_precision$n_by_padj2
alpha_sweep_precision[, c("p2pO_by_p_psi", "pPsi_by_p_psi", "pUnm_by_p_psi")] = alpha_sweep_precision[, c("n2pO_by_p_psi", "nPsi_by_p_psi", "nUnm_by_p_psi")] / alpha_sweep_precision$n_by_p_psi
alpha_sweep_precision[, c("p2pO_by_padj_psi", "pPsi_by_padj_psi", "pUnm_by_padj_psi")] = alpha_sweep_precision[, c("n2pO_by_padj_psi", "nPsi_by_padj_psi", "nUnm_by_padj_psi")] / alpha_sweep_precision$n_by_padj_psi

alpha_sweep_precision %>%
  dplyr::select(-starts_with("n")) %>%
  pivot_longer(cols=-c("alpha"), names_pattern = "p(.*)_by_(.*)", names_to =c("pos_type", "call_var")) %>%
  mutate(call_var = factor(call_var, levels=c("pval", "p_psi", "pval2", "padj", "padj_psi", "padj2"))) %>%
  ggplot(aes(alpha, value, fill = pos_type)) +
  geom_area(position = "fill") +
  facet_wrap(~call_var) +
  scale_y_continuous(labels = scales::percent)+
  scale_fill_manual(values=unname(ccodes[c("blue", "light_orange", "red")]))

alpha_sweep_precision %>%
  dplyr::select(-starts_with("n")) %>%
  pivot_longer(cols=-c("alpha"), names_pattern = "p(.*)_by_(.*)", names_to =c("pos_type", "call_var")) %>%
  mutate(call_var = factor(call_var, levels=c("pval", "p_psi", "pval2", "padj", "padj_psi", "padj2"))) %>%
  dplyr::filter(alpha==0.05)%>%
  ggplot(aes(call_var, value, fill = pos_type)) +
  geom_col(position = "fill") +
  scale_y_continuous(labels = scales::percent)+
  scale_fill_manual(values=unname(ccodes[c("blue", "light_orange", "red")]))

p2=alpha_sweep_precision %>%
  dplyr::select(-starts_with("n")) %>%
  pivot_longer(cols=-c("alpha"), names_pattern = "p(.*)_by_(.*)", names_to =c("pos_type", "call_var")) %>%
  mutate(call_var = factor(call_var, levels=c("pval", "p_psi", "pval2", "padj", "padj_psi", "padj2"))) %>%
  mutate(adj = ifelse(grepl("adj", call_var), "BH adjusted", "Unadjusted")) %>%
  mutate(adj = factor(adj, levels=c("Unadjusted", "BH adjusted"))) %>%
  dplyr::filter(alpha==0.05, !grepl("2", call_var))%>%
  ggplot(aes(call_var, value, fill = pos_type)) +
  geom_col(position = "fill") +
  facet_grid(cols=vars(adj), scales = "free_x", space="free_x")+
  scale_y_continuous(labels = scales::percent)+
  scale_fill_manual(values=unname(ccodes[c("blue", "light_orange", "red")]))+
  labs(y="Called positives")
p2

### === Recall alpha sweep === ###

alpha_sweep_recall = data.frame()
for (alpha in seq(0, 0.05, 0.0002)) {
  alpha_sweep_recall[nrow(alpha_sweep_recall)+1, "alpha"] = alpha
  for (this_pval in c("pval", "pval2", "padj", "padj2", "p_psi", "padj_psi")) {
    alpha_sweep_recall[nrow(alpha_sweep_recall), paste0("npos_detected_by_", this_pval)] = sum(results_flat_T[[this_pval]] <= alpha & results_flat_T$mod == "2pO")
    alpha_sweep_recall[nrow(alpha_sweep_recall), paste0("npos_missed_by_", this_pval)] = sum(results_flat_T[[this_pval]] > alpha & results_flat_T$mod == "2pO")
  }
}
alpha_sweep_recall %>%
  pivot_longer(cols=-c("alpha"), names_pattern = "npos_(.*)_by_(.*)", names_to =c("call", "call_var")) %>%
  mutate(call_var = factor(call_var, levels=c("pval", "p_psi", "pval2", "padj", "padj_psi", "padj2"))) %>%
  ggplot(aes(alpha, value, fill = call)) +
  geom_area(position = "fill") +
  facet_wrap(~call_var) +
  scale_y_continuous(labels = scales::percent)+
  scale_fill_manual(values=unname(ccodes[c("blue", "red")]))

alpha_sweep_recall %>%
  pivot_longer(cols=-c("alpha"), names_pattern = "npos_(.*)_by_(.*)", names_to =c("call", "call_var")) %>%
  mutate(call_var = factor(call_var, levels=c("pval", "p_psi", "pval2", "padj", "padj_psi", "padj2"))) %>%
  dplyr::filter(alpha==0.05)%>%
  ggplot(aes(call_var, value, fill = call)) +
  geom_col(position = "fill") +
  scale_y_continuous(labels = scales::percent)+
  scale_fill_manual(values=unname(ccodes[c("blue", "red")]))

p3=alpha_sweep_recall %>%
  pivot_longer(cols=-c("alpha"), names_pattern = "npos_(.*)_by_(.*)", names_to =c("call", "call_var")) %>%
  mutate(call_var = factor(call_var, levels=c("pval", "p_psi", "pval2", "padj", "padj_psi", "padj2"))) %>%
  mutate(adj = ifelse(grepl("adj", call_var), "BH adjusted", "Unadjusted")) %>%
  mutate(adj = factor(adj, levels=c("Unadjusted", "BH adjusted"))) %>%
  dplyr::filter(alpha==0.05, !grepl("2", call_var))%>%
  ggplot(aes(call_var, value, fill = call)) +
  geom_col(position = "fill") +
  facet_grid(cols=vars(adj), scales = "free_x", space="free_x")+
  scale_y_continuous(labels = scales::percent)+
  scale_fill_manual(values=unname(ccodes[c("blue", "red")]))+
  labs(y="Real positives")
p3

### === Precision recall === ###

precision_recall = data.frame()
alpha=0.05
for (sname in names(results)) {
  precision_recall[nrow(precision_recall)+1, "sname"] = sname
  this_res = results[[sname]]$eval_df %>%
    dplyr::filter(letter=="T") %>%
    mutate(mod_2pO = !is.na(mod_2pO) & mod_2pO)
  for (this_pval in c("pval", "pval2", "padj", "padj2", "p_psi", "padj_psi")) {
    precision_recall[nrow(precision_recall), paste0("precision_", this_pval)] = 
      sum(this_res[[this_pval]] <= alpha & this_res$mod_2pO) / 
      sum(this_res[[this_pval]] <= alpha)
    precision_recall[nrow(precision_recall), paste0("recall_", this_pval)] = 
      sum(this_res[[this_pval]] <= alpha & this_res$mod_2pO) / 
      sum(this_res$mod_2pO)
  }
}

precision_recall2 = precision_recall %>%
  pivot_longer(cols=-c(sname), names_pattern = "(precision|recall)_(.*)", names_to = c("metric", "call_var")) %>%
  pivot_wider(names_from=metric, values_from = value) %>%
  mutate(call_var = factor(call_var, levels=c("pval", "p_psi", "pval2", "padj", "padj_psi", "padj2"))) %>%
  mutate(adj = ifelse(grepl("adj", call_var), "BH adjusted", "Unadjusted")) %>%
  mutate(adj = factor(adj, levels=c("Unadjusted", "BH adjusted")))
ggplot(precision_recall2, aes(precision, recall, color=call_var))+
  geom_point()

p4=precision_recall2 %>%
  dplyr::filter(!grepl("2", call_var))%>%
  ggplot(., aes(call_var, precision, fill=call_var))+
  geom_bar(stat="summary")+
  geom_errorbar(stat="summary", width=0.2)+
  facet_grid(cols=vars(adj), scales = "free_x", space="free_x")+
  scale_fill_manual(values=unname(ccodes[c("blue", "light_blue", "orange", "red")]))+
  labs(y="Precision")
p4
p5=precision_recall2 %>%
  dplyr::filter(!grepl("2", call_var))%>%
  ggplot(., aes(call_var, recall, fill=call_var))+
  geom_bar(stat="summary")+
  geom_errorbar(stat="summary", width=0.2)+
  facet_grid(cols=vars(adj), scales = "free_x", space="free_x")+
  scale_fill_manual(values=unname(ccodes[c("blue", "light_blue", "orange", "red")]))+
  labs(y="Recall")
p5
(((p_benchmark | p1) + plot_layout(widths=c(6,4))) / (p2+p3+p4+p5+plot_layout(nrow=2))) + plot_layout(heights=c(1,2))
ggsave("./results_paper/figure_benchmark_pseu.pdf", width = 1*w_in, height=0.65*h_in)

#### QUANT ####

posi = 683
w_size = 15
pq1=results$ERR2103471$cov  %>%
  dplyr::filter(seq == "18S", pos>posi-w_size, pos<posi+w_size) %>%
  ggplot(.)+
  geom_col(aes(pos, raw, fill=quant), position = "identity", alpha = 1, width=1)+
  geom_line(aes(pos, baseline_quant), linewidth=1, color=ccodes["red"])+
  scale_x_continuous(expand=expansion(0))+
  scale_y_continuous(expand=expansion(mult = c(0, 0.1)))+
  scale_fill_gradientn(colors=ccodes[c("blue", "light_yellow", "red")], limits=c(0,1), na.value = ccodes["gray"])
pq1

posi = 2364
w_size = 15
pq2=results$ERR2103471$cov  %>%
  dplyr::filter(seq == "28S", pos>posi-w_size, pos<posi+w_size) %>%
  ggplot(.)+
  geom_col(aes(pos, raw, fill=quant), position = "identity", alpha = 1, width=1)+
  geom_line(aes(pos, baseline_quant), linewidth=1, color=ccodes["red"])+
  scale_x_continuous(expand=expansion(0))+
  scale_y_continuous(expand=expansion(mult = c(0, 0.1)))+
  scale_fill_gradientn(colors=ccodes[c("blue", "light_yellow", "red")], limits=c(0,1), na.value = ccodes["gray"])

(
  ((p_benchmark | p1) + plot_layout(widths=c(6,4))) / 
  (p2+p3+p4+p5+plot_layout(nrow=2)) /
  (pq1+pq2+plot_layout(guides="collect"))
) + plot_layout(heights=c(1,2, 1))
ggsave("./results_paper/figure_benchmark_pseu_quant.pdf", width = 1*w_in, height=1*h_in)

#### EXTRAS ####

##### Gaussian vs Poisson #####

cov = covs5p$ERR2103471$cov %>%
  dplyr::filter(seq == "5.8S")
cov2 = cov %>%
  mutate(raw = raw+1)
w_size = 9
degree = 1
nn = w_size / nrow(cov)
fit1 = locfit(raw ~ lp(pos, deg=degree, nn=nn), kern="tria", data=cov)
fit2 = locfit(raw ~ lp(pos, deg=degree, nn=nn), kern="tria", data=cov, family="qpoisson")
cov$baseline1 = predict(fit1, cov$pos)
cov$baseline2 = predict(fit2, cov$pos)

ggplot(cov) +
  geom_col(aes(pos, raw))+
  geom_line(aes(pos, baseline1), color="red")+
  geom_line(aes(pos, baseline2), color="blue")

##### Low quality samples #####

posi = 683
w_size = 100
p1=results$ERR2103471$cov  %>%
  dplyr::filter(seq == "18S", pos>posi-w_size, pos<posi+w_size) %>%
  ggplot(.)+
  geom_col(aes(pos, norm, fill=pmin(0, zscore)), position = "identity", alpha = 1, width=1)+
  geom_line(aes(pos, baseline), linewidth=1, color=ccodes["red"])+
  scale_x_continuous(expand=expansion(0))+
  scale_y_continuous(expand=expansion(mult = c(0, 0.1)))
p2=results$ERR3607376$cov  %>%
  dplyr::filter(seq == "18S", pos>posi-w_size, pos<posi+w_size) %>%
  ggplot(.)+
  geom_col(aes(pos, norm, fill=pmin(0, zscore)), position = "identity", alpha = 1, width=1)+
  geom_line(aes(pos, baseline), linewidth=1, color=ccodes["red"])+
  scale_x_continuous(expand=expansion(0))+
  scale_y_continuous(expand=expansion(mult = c(0, 0.1)))
p1/p2

ggplot(results_flat, aes(zscore, color=sname))+
  geom_density()
ggplot(results_flat, aes(zscore, color=sname%in%c("ERR3607376", "ERR3607377")))+
  geom_density()

#### WRITE FILES ####

bed = known_sites_taoka %>%
  dplyr::filter(mod_2pO | mod_psi) %>%
  mutate(start = pos - 1, end=start+1, name=identity, score=500, strand="*") %>%
  mutate(thickStart=start, thickEnd=end, itemRgb = ifelse(mod_2pO, "0,255,0", "255,0,0")) %>%
  dplyr::select(seq, start, end, name, score, strand, thickStart, thickEnd, itemRgb)
write.table(bed, "./results_paper/beds/known_sites_taoka.bed", sep="\t", col.names = F, row.names = F, quote=F)

for (sname in names(results)) {
  results[[sname]]$cov %>%
    mutate(start = pos - 1, end=start+1, name=".", score=500, strand="*") %>%
    mutate(thickStart=start, thickEnd=end, itemRgb = ifelse(pval < 0.05, "246,86,83", "0,114,158"))%>%
    dplyr::select(seq, start, end, name, score, strand, thickStart, thickEnd, itemRgb) %>%
    write.table(., sprintf("./results_paper/beds/%s.bed", sname), sep="\t", col.names = F, row.names = F, quote=F)
}

save.image("./results_paper/checkpoint.Rdata")
