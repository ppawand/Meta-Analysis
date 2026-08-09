#################
# library
##################
library(ggplot2)
library(metafor)
library(dplyr)
library(tidyr)
library(readxl)
library(party)
library(ggpubr)
library(patchwork)



# Summarize a data by a provide categorical variable and calculate bootstrapped 
# weighted mean and confidence interval for each category

source("~/Desktop/Meta_analysis_final/Meta-analysis_Data_Git/bootstrap mean and CI.R")
source("~/Desktop/Meta_analysis_final/Meta-analysis_Data_Git/var_importance.R")
source("~/Desktop/Meta_analysis_final/Meta-analysis_Data_Git/meta_diagnostics.R")

##################
# data
##################
mbiomass <- read_excel("~/Desktop/Meta_analysis_final/MetaData.xlsx", sheet = 1)

mbiomass <- mbiomass %>% dplyr::select(studyID, map, mat, env.type, ph, pH.level, irrigation.status,
                                ecosystem, Warming.technique, magnitude, magnitude.of.warming, 
                                duration, warming.duration, deg.duration,
                                LRR, var, weight, weight.adjusted, weighted.lnR, 
                                variable)

mbiomass[c("studyID", "env.type", "pH.level", "ecosystem", "Warming.technique",
           "irrigation.status", "magnitude.of.warming", "warming.duration")] <-
  lapply(mbiomass[c("studyID", "env.type", "pH.level", "ecosystem", "Warming.technique",
                    "irrigation.status","magnitude.of.warming","warming.duration")], factor)
sapply(mbiomass, class)

# Rename and reorder the factor levels
mbiomass$env.type <- factor(mbiomass$env.type,
                            levels = c("semi-arid", "subhumid"),
                            labels = c("Semi-arid", "Subhumid"))

mbiomass$pH.level <- factor(mbiomass$pH.level,
                            levels = c("Acidic", "Neutral", "Alkaline"),
                            labels = c("Acidic", "Neutral", "Alkaline"))

mbiomass$magnitude.of.warming <- factor(mbiomass$magnitude.of.warming,
                                    levels = c("< 2", "> 2"),
                                    labels = c("Low", "High"))

mbiomass$warming.duration <- factor(mbiomass$warming.duration,
                                    levels = c("<= 2", "2-5", ">=5"),
                                    labels = c("Short", "Medium", "Long"))

mbiomass$irrigation.status <- factor(mbiomass$irrigation.status,
                                     levels = c("yes", "no"),
                                     labels = c("Irrigated", "Non-irrigated"))

(pred_rank_mbiomass <- 
  var_importance(mbiomass) + ggtitle("Predictors of microbial abundances") +
  theme(plot.title = element_text(hjust = 0.5, size = 14)) + 
    ylab("Variable importance score") +
  scale_x_discrete(labels = c("Ecosystem type", "Irrigation", "Warming Methods","Soil pH",
                              "Warming magnitude", "Climate region", "Warming duration")) +
  theme(panel.grid = element_blank()))



# overall effects of warming

overall_effect <- as.data.frame(bootstrap_mean_ci(data = mbiomass,
                  cat_var = "variable",
                  num_var = "LRR"))


overall_effect <- overall_effect %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                            lci_per = ((exp(lower_ci) - 1) * 100),
                                            uci_per = ((exp(upper_ci) - 1) * 100))

(overall_biomass_plot <- 
  ggplot(overall_effect, aes(factor(category, levels = c("MBC", "Gram Positive Bacteria",
                                                        "Gram Negative Bacteria", "Bacteria",
                                                        "Fungi", "Total Microbial Biomass")),
                            mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + 
  geom_text(aes(label= n, vjust = 2)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Microbial Groups", y = "Warming effect size (%)",
       title = "Microbial biomass") +
  scale_x_discrete(breaks = c("MBC", "Gram Positive Bacteria",
                              "Gram Negative Bacteria", "Bacteria",
                              "Fungi", "Total Microbial Biomass"),
                   labels = c("MBC", "G+ Bacterial Lipid", "G- Bacterial Lipid",
                              "Bacterial Lipid", "Fungal Lipid",
                              "Total Lipid")) +
    theme_classic(base_size = 14) + coord_flip() +
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
        legend.position = "top",
        legend.title = element_blank(),
        plot.title = element_text(hjust = 0.5, size = 14),
        axis.title.y = element_blank()))



################
# MBC
################

mbc <- mbiomass %>% filter(variable == "MBC")


mbc_ecosystem <- bootstrap_mean_ci(data = mbc,
                  cat_var = "ecosystem",
                  num_var = "LRR")
mbc_ecosystem <- mbc_ecosystem %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                            lci_per = ((exp(lower_ci) - 1) * 100),
                                            uci_per = ((exp(upper_ci) - 1) * 100))

(mbc_ecosystem_plot <- 
  ggplot(mbc_ecosystem, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 49, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Ecosystem types", y = NULL, title = "MBC") +
    scale_y_continuous(limits = c(-15, 50)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text= element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(5,0,0,0),
          plot.title = element_text(hjust = 0.5, size = 14),
          axis.title.y = element_blank())  +
    coord_flip())

mbc_envtype <- bootstrap_mean_ci(data = mbc,
                                   cat_var = "env.type",
                                   num_var = "LRR")
mbc_envtype <- mbc_envtype %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                          lci_per = ((exp(lower_ci) - 1) * 100),
                                          uci_per = ((exp(upper_ci) - 1) * 100))

(mbc_envtype_plot <- 
    ggplot(mbc_envtype, aes(category, mean_per)) + 
    geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
    geom_text(aes(x = category, y = 49, label= n, hjust = 0)) +
    geom_hline(yintercept = 0, linetype = "dotted") +
    geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                  width = 0, linewidth = 0.7,
                  position = position_dodge(width = 0.35)) +
    labs(x = "Environment Types", y = NULL) +
    scale_y_continuous(limits = c(-15, 50)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    coord_flip())



mbc_technique <- bootstrap_mean_ci(data = mbc,
                  cat_var = "Warming.technique",
                  num_var = "LRR")

mbc_technique <- mbc_technique %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                          lci_per = ((exp(lower_ci) - 1) * 100),
                                          uci_per = ((exp(upper_ci) - 1) * 100))

(mbc_technique_plot <- 
  ggplot(mbc_technique, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 49, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Warming Methods", y = NULL) +
    scale_y_continuous(limits = c(-15, 50)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    coord_flip())

mbc_ph <- bootstrap_mean_ci(data = mbc,
                  cat_var = "pH.level",
                  num_var = "LRR")
mbc_ph <- mbc_ph %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                          lci_per = ((exp(lower_ci) - 1) * 100),
                                          uci_per = ((exp(upper_ci) - 1) * 100))

(mbc_ph_plot <- 
  ggplot(mbc_ph, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
    geom_text(aes(x = category, y = 49, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "pH Levels", y = NULL) +
    scale_y_continuous(limits = c(-15, 50)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    coord_flip())


mbc_magnitude <- bootstrap_mean_ci(data = mbc,
                  cat_var = "magnitude.of.warming",
                  num_var = "LRR")

mbc_magnitude <- mbc_magnitude %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                          lci_per = ((exp(lower_ci) - 1) * 100),
                                          uci_per = ((exp(upper_ci) - 1) * 100))

(mbc_magnitude_plot <-
  ggplot(mbc_magnitude, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
    geom_text(aes(x = category, y = 49, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Magnitude", y = NULL) +
    scale_y_continuous(limits = c(-15, 50)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    coord_flip())


mbc_duration <- bootstrap_mean_ci(data = mbc,
                  cat_var = "warming.duration",
                  num_var = "LRR")

mbc_duration <- mbc_duration %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                          lci_per = ((exp(lower_ci) - 1) * 100),
                                          uci_per = ((exp(upper_ci) - 1) * 100))

(mbc_duration_plot <-
  ggplot(mbc_duration, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
    geom_text(aes(x = category, y = 49, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Ecosystem types", y = NULL) +
    scale_y_continuous(limits = c(-15, 50)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    coord_flip())



mbc_irrigation <- bootstrap_mean_ci(data = mbc,
                                   cat_var = "irrigation.status",
                                   num_var = "LRR")
mbc_irrigation <- mbc_irrigation %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                          lci_per = ((exp(lower_ci) - 1) * 100),
                                          uci_per = ((exp(upper_ci) - 1) * 100))

(mbc_irrigation_plot <- 
    ggplot(mbc_irrigation, aes(category, mean_per)) + 
    geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
    geom_text(aes(x = category, y = 49, label= n, hjust = 0)) +
    geom_hline(yintercept = 0, linetype = "dotted") +
    geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                  width = 0, linewidth = 0.7,
                  position = position_dodge(width = 0.35)) +
    labs(x = "Irrigation", y = "Warming effect size (%)") +
    scale_y_continuous(limits = c(-15, 50)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank(),
          plot.margin = margin(0,0,5,0),
          axis.title.y = element_blank())  +
    coord_flip())



##################
# Bacterial Biomass
#################

bacteria <- mbiomass %>% filter(variable == "Bacteria")


bacteria_ecosystem <- bootstrap_mean_ci(data = bacteria,
                                   cat_var = "ecosystem",
                                   num_var = "LRR")
bacteria_ecosystem <- bacteria_ecosystem %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                          lci_per = ((exp(lower_ci) - 1) * 100),
                                          uci_per = ((exp(upper_ci) - 1) * 100))

(bacteria_ecosystem_plot <- 
  ggplot(bacteria_ecosystem, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
    geom_text(aes(x = category, y = 29, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Ecosystem types", y = NULL, title = "Bacterial lipid biomass") +
    scale_y_continuous(limits = c(-25, 30)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.title = element_text(hjust = 0.5, size = 14),
          plot.margin = margin(5,0,0,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 1.5, y = -20, label = "Ecosystem\ntype") +
    coord_flip())


bacteria_envtype <- bootstrap_mean_ci(data = bacteria,
                                 cat_var = "env.type",
                                 num_var = "LRR")
bacteria_envtype <- bacteria_envtype %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                      lci_per = ((exp(lower_ci) - 1) * 100),
                                      uci_per = ((exp(upper_ci) - 1) * 100))

(bacteria_envtype_plot <- 
    ggplot(bacteria_envtype, aes(category, mean_per)) + 
    geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
    geom_text(aes(x = category, y = 29, label= n, hjust = 0)) +
    geom_hline(yintercept = 0, linetype = "dotted") +
    geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                  width = 0, linewidth = 0.7,
                  position = position_dodge(width = 0.35)) +
    labs(x = "Environment Types", y = NULL) +
    scale_y_continuous(limits = c(-25, 30)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 1.5, y = -20, label = "Climate\nregion") +
    coord_flip())


bacteria_technique <- bootstrap_mean_ci(data = bacteria,
                                   cat_var = "Warming.technique",
                                   num_var = "LRR")

bacteria_technique <- bacteria_technique %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                          lci_per = ((exp(lower_ci) - 1) * 100),
                                          uci_per = ((exp(upper_ci) - 1) * 100))

(bacteria_technique_plot <-
  ggplot(bacteria_technique, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 29, label= n, vjust = 2)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Warming Methods", y = NULL) +
    scale_y_continuous(limits = c(-25, 30)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 2, y = -20, label = "Warming\nmethods") +
    coord_flip())

bacteria_ph <- bootstrap_mean_ci(data = bacteria,
                            cat_var = "pH.level",
                            num_var = "LRR")
bacteria_ph <- bacteria_ph %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                            lci_per = ((exp(lower_ci) - 1) * 100),
                            uci_per = ((exp(upper_ci) - 1) * 100))

(bacteria_ph_plot <-
  ggplot(bacteria_ph, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 29, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "pH Levels", y = NULL) +
    scale_y_continuous(limits = c(-25, 30)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 2, y = -20, label = "Soil pH") +
    coord_flip())


bacteria_magnitude <- bootstrap_mean_ci(data = bacteria,
                                   cat_var = "magnitude.of.warming",
                                   num_var = "LRR")

bacteria_magnitude <- bacteria_magnitude %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                          lci_per = ((exp(lower_ci) - 1) * 100),
                                          uci_per = ((exp(upper_ci) - 1) * 100))

(bacteria_magnitude_plot <-
  ggplot(bacteria_magnitude, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 29, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Magnitude", y = NULL) +
    scale_y_continuous(limits = c(-25, 30)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 1.5, y = -20, label = "Warming\nmagnitude") +
    coord_flip())


bacteria_duration <- bootstrap_mean_ci(data = bacteria,
                                  cat_var = "warming.duration",
                                  num_var = "LRR")

bacteria_duration <- bacteria_duration %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                        lci_per = ((exp(lower_ci) - 1) * 100),
                                        uci_per = ((exp(upper_ci) - 1) * 100))

(bacteria_duration_plot <-
  ggplot(bacteria_duration, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 29, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Ecosystem types", y = NULL) +
    scale_y_continuous(limits = c(-25, 30)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 2, y = -20, label = "Warming\nduration") +
    coord_flip())

bacteria_irrigation <- bootstrap_mean_ci(data = bacteria,
                                    cat_var = "irrigation.status",
                                    num_var = "LRR")
bacteria_irrigation <- bacteria_irrigation %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                            lci_per = ((exp(lower_ci) - 1) * 100),
                                            uci_per = ((exp(upper_ci) - 1) * 100))

(bacteria_irrigation_plot <- 
    ggplot(bacteria_irrigation, aes(category, mean_per)) + 
    geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
    geom_text(aes(x = category, y = 29, label= n, hjust = 0)) +
    geom_hline(yintercept = 0, linetype = "dotted") +
    geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                  width = 0, linewidth = 0.7,
                  position = position_dodge(width = 0.35)) +
    labs(x = "Irrigation", y = "Warming effect size (%)") +
    scale_y_continuous(limits = c(-25, 30)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          plot.margin = margin(0,0,5,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 1.5, y = -20, label = "Irrigation") +
    coord_flip())

###########################
# Fungal Biomass
###########################
fungi <- mbiomass %>% filter(variable == "Fungi")


fungi_ecosystem <- bootstrap_mean_ci(data = fungi,
                                   cat_var = "ecosystem",
                                   num_var = "LRR")
fungi_ecosystem <- fungi_ecosystem %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                          lci_per = ((exp(lower_ci) - 1) * 100),
                                          uci_per = ((exp(upper_ci) - 1) * 100))

(fungi_ecosystem_plot <-
  ggplot(fungi_ecosystem, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 29, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Ecosystem types", y = NULL, title = "Fungal lipid biomass") +
    scale_y_continuous(limits = c(-40, 30)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text= element_blank(),
          axis.ticks = element_blank(),
          plot.title = element_text(hjust = 0.5, size = 14),
          plot.margin = margin(5,0,0,0),
          axis.title.y = element_blank())  +
    coord_flip())

fungi_envtype <- bootstrap_mean_ci(data = fungi,
                                 cat_var = "env.type",
                                 num_var = "LRR")
fungi_envtype <- fungi_envtype %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                      lci_per = ((exp(lower_ci) - 1) * 100),
                                      uci_per = ((exp(upper_ci) - 1) * 100))

(fungi_envtype_plot <- 
    ggplot(fungi_envtype, aes(category, mean_per)) + 
    geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
    geom_text(aes(x = category, y = 29, label= n, hjust  =0)) +
    geom_hline(yintercept = 0, linetype = "dotted") +
    geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                  width = 0, linewidth = 0.7,
                  position = position_dodge(width = 0.35)) +
    labs(x = "Environment Types", y = NULL) +
    scale_y_continuous(limits = c(-40, 30)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text= element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    coord_flip())



fungi_technique <- bootstrap_mean_ci(data = fungi,
                                   cat_var = "Warming.technique",
                                   num_var = "LRR")

fungi_technique <- fungi_technique %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                          lci_per = ((exp(lower_ci) - 1) * 100),
                                          uci_per = ((exp(upper_ci) - 1) * 100))

(fungi_technique_plot <-
  ggplot(fungi_technique, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 29, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Warming Methods", y = NULL) +
    scale_y_continuous(limits = c(-40, 30)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text= element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    coord_flip())

fungi_ph <- bootstrap_mean_ci(data = fungi,
                            cat_var = "pH.level",
                            num_var = "LRR")
fungi_ph <- fungi_ph %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                            lci_per = ((exp(lower_ci) - 1) * 100),
                            uci_per = ((exp(upper_ci) - 1) * 100))

(fungi_ph_plot <- 
  ggplot(fungi_ph, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 29, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "pH Levels", y = NULL) +
    scale_y_continuous(limits = c(-40, 30)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    coord_flip())


fungi_magnitude <- bootstrap_mean_ci(data = fungi,
                                   cat_var = "magnitude.of.warming",
                                   num_var = "LRR")

fungi_magnitude <- fungi_magnitude %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                          lci_per = ((exp(lower_ci) - 1) * 100),
                                          uci_per = ((exp(upper_ci) - 1) * 100))

(fungi_magnitude_plot <- 
  ggplot(fungi_magnitude, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 29, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Magnitude", y = NULL) +
    scale_y_continuous(limits = c(-40, 30)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    coord_flip())


fungi_duration <- bootstrap_mean_ci(data = fungi,
                                  cat_var = "warming.duration",
                                  num_var = "LRR")

fungi_duration <- fungi_duration %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                        lci_per = ((exp(lower_ci) - 1) * 100),
                                        uci_per = ((exp(upper_ci) - 1) * 100))

(fungi_duration_plot <- 
  ggplot(fungi_duration, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 29, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Ecosystem types", y = NULL) +
    scale_y_continuous(limits = c(-40, 30)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    coord_flip())

fungi_irrigation <- bootstrap_mean_ci(data = fungi,
                                    cat_var = "irrigation.status",
                                    num_var = "LRR")
fungi_irrigation <- fungi_irrigation %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                            lci_per = ((exp(lower_ci) - 1) * 100),
                                            uci_per = ((exp(upper_ci) - 1) * 100))

(fungi_irrigation_plot <- 
    ggplot(fungi_irrigation, aes(category, mean_per)) + 
    geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
    geom_text(aes(x = category, y = 29, label= n, hjust = 0)) +
    geom_hline(yintercept = 0, linetype = "dotted") +
    geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                  width = 0, linewidth = 0.7,
                  position = position_dodge(width = 0.35)) +
    labs(x = "Irrigation", y = "Warming effect size (%)") +
    scale_y_continuous(limits = c(-40, 30)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank(),
          plot.margin = margin(0,0,5,0),
          axis.title.y = element_blank())  +
    coord_flip())

###########################
# Gram positive bacteria
###########################
Gpos.bacteria <- mbiomass %>% filter(variable == "Gram Positive Bacteria")

gpos_ecosystem <- bootstrap_mean_ci(data = Gpos.bacteria,
                                   cat_var = "ecosystem",
                                   num_var = "LRR")
gpos_ecosystem <- gpos_ecosystem %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                          lci_per = ((exp(lower_ci) - 1) * 100),
                                          uci_per = ((exp(upper_ci) - 1) * 100))

(Gpos_ecosystem_plot <-
  ggplot(gpos_ecosystem, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x =category, y = 34, label= n, hjust  =0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Ecosystem types", y = NULL, title =  "Gram-positive\nbacterial biomass") +
    scale_y_continuous(limits = c(-20, 35)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.title = element_text(hjust = 0.5, size = 14),
          plot.margin = margin(5,0,0,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 1.5, y = -15, label = "Ecosystem\ntype") +
    coord_flip())


Gpos_envtype <- bootstrap_mean_ci(data = Gpos.bacteria,
                                 cat_var = "env.type",
                                 num_var = "LRR")
Gpos_envtype <- Gpos_envtype %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                      lci_per = ((exp(lower_ci) - 1) * 100),
                                      uci_per = ((exp(upper_ci) - 1) * 100))

(Gpos_envtype_plot <- 
    ggplot(Gpos_envtype, aes(category, mean_per)) + 
    geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
    geom_text(aes(x = category, y = 34, label= n, hjust = 0)) +
    geom_hline(yintercept = 0, linetype = "dotted") +
    geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                  width = 0, linewidth = 0.7,
                  position = position_dodge(width = 0.35)) +
    labs(x = "Environment Types", y = NULL) +
    scale_y_continuous(limits = c(-20, 35)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.y = element_text(size = 11),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 1.5, y = -15, label = "Climate\nregion") +
    coord_flip())



gpos_technique <- bootstrap_mean_ci(data = Gpos.bacteria,
                                   cat_var = "Warming.technique",
                                   num_var = "LRR")

gpos_technique <- gpos_technique %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                          lci_per = ((exp(lower_ci) - 1) * 100),
                                          uci_per = ((exp(upper_ci) - 1) * 100))

(Gpos_technique_plot <-
  ggplot(gpos_technique, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 34, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Warming Methods", y = NULL) +
    scale_y_continuous(limits = c(-20, 35)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 2, y = -15, label = "Warming\nmethods") +
    coord_flip())

gpos_ph <- bootstrap_mean_ci(data = Gpos.bacteria,
                            cat_var = "pH.level",
                            num_var = "LRR")
gpos_ph <- gpos_ph %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                            lci_per = ((exp(lower_ci) - 1) * 100),
                            uci_per = ((exp(upper_ci) - 1) * 100))

(Gpos_ph_plot <- 
  ggplot(gpos_ph, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 34, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "pH Levels", y = NULL) +
    scale_y_continuous(limits = c(-20, 35)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 2, y = -15, label = "Soil pH") +
    coord_flip())


gpos_magnitude <- bootstrap_mean_ci(data = Gpos.bacteria,
                                   cat_var = "magnitude.of.warming",
                                   num_var = "LRR")

gpos_magnitude <- gpos_magnitude %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                          lci_per = ((exp(lower_ci) - 1) * 100),
                                          uci_per = ((exp(upper_ci) - 1) * 100))

(Gpos_magnitude_plot <-
  ggplot(gpos_magnitude, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 34, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Magnitude", y = NULL) +
    scale_y_continuous(limits = c(-20, 35)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 1.5, y = -15, label = "Warming\nmagnitude") +
    coord_flip())

gpos_duration <- bootstrap_mean_ci(data = Gpos.bacteria,
                                  cat_var = "warming.duration",
                                  num_var = "LRR")

gpos_duration <- gpos_duration %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                        lci_per = ((exp(lower_ci) - 1) * 100),
                                        uci_per = ((exp(upper_ci) - 1) * 100))

(Gpos_duration_plot <- 
  ggplot(gpos_duration, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 34, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "duration", y = NULL) +
    scale_y_continuous(limits = c(-20, 35)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 2, y = -15, label = "Warming\nduration") +
    coord_flip())

Gpos_irrigation <- bootstrap_mean_ci(data = Gpos.bacteria,
                                    cat_var = "irrigation.status",
                                    num_var = "LRR")
Gpos_irrigation <- Gpos_irrigation %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                            lci_per = ((exp(lower_ci) - 1) * 100),
                                            uci_per = ((exp(upper_ci) - 1) * 100))

(Gpos_irrigation_plot <- 
    ggplot(Gpos_irrigation, aes(category, mean_per)) + 
    geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
    geom_text(aes(x = category, y = 34, label= n, hjust = 0)) +
    geom_hline(yintercept = 0, linetype = "dotted") +
    geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                  width = 0, linewidth = 0.7,
                  position = position_dodge(width = 0.35)) +
    labs(x = "Irrigation", y = "Warming effect size (%)") +
    scale_y_continuous(limits = c(-20, 35)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          plot.margin = margin(0,0,5,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 1.5, y = -15, label = "Irrigation") +
    coord_flip())


###########################
# Gram negative bacteria
###########################
Gneg.bacteria <- mbiomass %>% filter(variable == "Gram Negative Bacteria")

gneg_ecosystem <- bootstrap_mean_ci(data = Gneg.bacteria,
                                   cat_var = "ecosystem",
                                   num_var = "LRR")
gneg_ecosystem <- gneg_ecosystem %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                          lci_per = ((exp(lower_ci) - 1) * 100),
                                          uci_per = ((exp(upper_ci) - 1) * 100))

(Gneg_ecosystem_plot <- 
  ggplot(gneg_ecosystem, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 44, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Ecosystem types", y = NULL, title = "Gram-negative\nbacterial biomass") +
    scale_y_continuous(limits = c(-20, 45)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          plot.title = element_text(hjust = 0.5, size = 14),
          plot.margin = margin(5,0,0,0),
          axis.title.y = element_blank())  +
    coord_flip())


Gneg_envtype <- bootstrap_mean_ci(data = Gneg.bacteria,
                                 cat_var = "env.type",
                                 num_var = "LRR")
Gneg_envtype <- Gneg_envtype %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                      lci_per = ((exp(lower_ci) - 1) * 100),
                                      uci_per = ((exp(upper_ci) - 1) * 100))

(Gneg_envtype_plot <- 
    ggplot(Gneg_envtype, aes(category, mean_per)) + 
    geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
    geom_text(aes(x = category, y = 44, label= n, hjust = 0)) +
    geom_hline(yintercept = 0, linetype = "dotted") +
    geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                  width = 0, linewidth = 0.7,
                  position = position_dodge(width = 0.35)) +
    labs(x = "Environment Types", y = NULL) +
    scale_y_continuous(limits = c(-20, 45)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    coord_flip())


gneg_technique <- bootstrap_mean_ci(data = Gneg.bacteria,
                                   cat_var = "Warming.technique",
                                   num_var = "LRR")

gneg_technique <- gneg_technique %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                          lci_per = ((exp(lower_ci) - 1) * 100),
                                          uci_per = ((exp(upper_ci) - 1) * 100))

(Gneg_technique_plot <- 
  ggplot(gneg_technique, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 44, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Warming Methods", y = NULL) +
    scale_y_continuous(limits = c(-20, 45)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    coord_flip())

gneg_ph <- bootstrap_mean_ci(data = Gneg.bacteria,
                            cat_var = "pH.level",
                            num_var = "LRR")
gneg_ph <- gneg_ph %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                            lci_per = ((exp(lower_ci) - 1) * 100),
                            uci_per = ((exp(upper_ci) - 1) * 100))

(Gneg_ph_plot <-
  ggplot(gneg_ph, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 44, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "pH Levels", y = NULL) +
    scale_y_continuous(limits = c(-20, 45)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    coord_flip())


gneg_magnitude <- bootstrap_mean_ci(data = Gneg.bacteria,
                                   cat_var = "magnitude.of.warming",
                                   num_var = "LRR")

gneg_magnitude <- gneg_magnitude %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                          lci_per = ((exp(lower_ci) - 1) * 100),
                                          uci_per = ((exp(upper_ci) - 1) * 100))

(Gneg_magnitude_plot <-
  ggplot(gneg_magnitude, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 44, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Magnitude", y = NULL) +
    scale_y_continuous(limits = c(-20, 45)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    coord_flip())


gneg_duration <- bootstrap_mean_ci(data = Gneg.bacteria,
                                  cat_var = "warming.duration",
                                  num_var = "LRR")

gneg_duration <- gneg_duration %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                        lci_per = ((exp(lower_ci) - 1) * 100),
                                        uci_per = ((exp(upper_ci) - 1) * 100))

(Gneg_duration_plot <-
  ggplot(gneg_duration, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 44, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Duration", y = NULL) +
    scale_y_continuous(limits = c(-20, 45)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    coord_flip())

Gneg_irrigation <- bootstrap_mean_ci(data = Gneg.bacteria,
                                    cat_var = "irrigation.status",
                                    num_var = "LRR")
Gneg_irrigation <- Gneg_irrigation %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                            lci_per = ((exp(lower_ci) - 1) * 100),
                                            uci_per = ((exp(upper_ci) - 1) * 100))

(Gneg_irrigation_plot <- 
    ggplot(Gneg_irrigation, aes(category, mean_per)) + 
    geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
    geom_text(aes(x= category, y = 44, label= n, hjust = 0)) +
    geom_hline(yintercept = 0, linetype = "dotted") +
    geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                  width = 0, linewidth = 0.7,
                  position = position_dodge(width = 0.35)) +
    labs(x = "Irrigation", y = "Warming effect size (%)") +
    scale_y_continuous(limits = c(-20, 45)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank(),
          plot.margin = margin(0,0,5,0),
          axis.title.y = element_blank())  +
    coord_flip())


#######################
# total biomass
#####################
total.mbiomass <- mbiomass %>% filter(variable == "Total Microbial Biomass")


tbiomass_ecosystem <- bootstrap_mean_ci(data = total.mbiomass,
                                   cat_var = "ecosystem",
                                   num_var = "LRR")
tbiomass_ecosystem <- tbiomass_ecosystem %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                          lci_per = ((exp(lower_ci) - 1) * 100),
                                          uci_per = ((exp(upper_ci) - 1) * 100))
tbiomass_ecosystem$category <- factor(tbiomass_ecosystem$category,
                                      levels = c("Agroecosystem", "Grassland"))

(tbiomass_ecosystem_plot <-
  ggplot(tbiomass_ecosystem, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 49, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Ecosystem types", y = NULL, title = "Microbial lipid biomass") +
    scale_y_continuous(limits = c(-15, 50)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.title = element_text(hjust = 0.5, size = 14),
          plot.margin = margin(5,0,0,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 1.5, y = -9, label = "Ecosystem\ntype") +
    scale_x_discrete(drop = FALSE) +
    coord_flip())

tbiomass_envtype <- bootstrap_mean_ci(data = total.mbiomass,
                                 cat_var = "env.type",
                                 num_var = "LRR")
tbiomass_envtype <- tbiomass_envtype %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                      lci_per = ((exp(lower_ci) - 1) * 100),
                                      uci_per = ((exp(upper_ci) - 1) * 100))

(tbiomass_envtype_plot <- 
    ggplot(tbiomass_envtype, aes(category, mean_per)) + 
    geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
    geom_text(aes(x = category, y = 49, label= n, hjust = 0)) +
    geom_hline(yintercept = 0, linetype = "dotted") +
    geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                  width = 0, linewidth = 0.7,
                  position = position_dodge(width = 0.35)) +
    labs(x = "Environment Types", y = NULL) +
    scale_y_continuous(limits = c(-15, 50)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 1.5 , y = -10, label = "Climate\nregion") +
    coord_flip())



tbiomass_technique <- bootstrap_mean_ci(data = total.mbiomass,
                                   cat_var = "Warming.technique",
                                   num_var = "LRR")

tbiomass_technique <- tbiomass_technique %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                          lci_per = ((exp(lower_ci) - 1) * 100),
                                          uci_per = ((exp(upper_ci) - 1) * 100))

tbiomass_technique$category <- factor(tbiomass_technique$category,
                                      levels = c("Heating Cables", "Infrared Heaters",
                                                 "Open-top Chamber"))

(tbiomass_technique_plot <-
  ggplot(tbiomass_technique, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 49, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Warming Methods", y = NULL) +
    scale_y_continuous(limits = c(-15, 50)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 2, y = -10, label = "Warming\nmethods") +
    scale_x_discrete(drop = FALSE) +
    coord_flip())

tbiomass_ph <- bootstrap_mean_ci(data = total.mbiomass,
                            cat_var = "pH.level",
                            num_var = "LRR")
tbiomass_ph <- tbiomass_ph %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                            lci_per = ((exp(lower_ci) - 1) * 100),
                            uci_per = ((exp(upper_ci) - 1) * 100))

(tbiomass_ph_plot <-
  ggplot(tbiomass_ph, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
    geom_text(aes(x = category, y = 49, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "pH Levels", y = NULL) +
    scale_y_continuous(limits = c(-15, 50)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 2, y = -10, label = "Soil\npH") +
    coord_flip())


tbiomass_magnitude <- bootstrap_mean_ci(data = total.mbiomass,
                                   cat_var = "magnitude.of.warming",
                                   num_var = "LRR")

tbiomass_magnitude <- tbiomass_magnitude %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                          lci_per = ((exp(lower_ci) - 1) * 100),
                                          uci_per = ((exp(upper_ci) - 1) * 100))

(tbiomass_magnitude_plot <-
  ggplot(tbiomass_magnitude, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 49, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Magnitude", y = NULL) +
    scale_y_continuous(limits = c(-15, 50)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 1.5, y = -8.5, label = "Warming\nmagnitude") +
    coord_flip())


tbiomass_duration <- bootstrap_mean_ci(data = total.mbiomass,
                                  cat_var = "warming.duration",
                                  num_var = "LRR")

tbiomass_duration <- tbiomass_duration %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                        lci_per = ((exp(lower_ci) - 1) * 100),
                                        uci_per = ((exp(upper_ci) - 1) * 100))

(tbiomass_duration_plot <-
  ggplot(tbiomass_duration, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 49, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Ecosystem types", y = NULL) +
    scale_y_continuous(limits = c(-15, 50)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 2, y = -10, label = "Warming\nduration") +
    coord_flip())

tbiomass_irrigation <- bootstrap_mean_ci(data = total.mbiomass,
                                    cat_var = "irrigation.status",
                                    num_var = "LRR")
tbiomass_irrigation <- tbiomass_irrigation %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                            lci_per = ((exp(lower_ci) - 1) * 100),
                                            uci_per = ((exp(upper_ci) - 1) * 100))

(tbiomass_irrigation_plot <- 
    ggplot(tbiomass_irrigation, aes(category, mean_per)) + 
    geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
    geom_text(aes(x = category, y = 49, label= n, hjust = 0)) +
    geom_hline(yintercept = 0, linetype = "dotted") +
    geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                  width = 0, linewidth = 0.7,
                  position = position_dodge(width = 0.35)) +
    labs(x = "Irrigation", y = "Warming effect size (%)") +
    scale_y_continuous(limits = c(-15, 50)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          plot.margin = margin(0,0,5,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 1.5, y = -10, label = "Irrigation") +
    coord_flip())



##################################################################
# activity
##################################################################
mfunction <- read_excel("~/Desktop/Meta_analysis_final/MetaData.xlsx", sheet = 2)



mfunction <- mfunction %>% dplyr::select(studyID, map, mat, env.type, ph, pH.level, irrigation.status,
                                ecosystem, Warming.technique, magnitude, magnitude.of.warming, 
                                duration, warming.duration, deg.duration,
                                LRR, var, weight, weight.adjusted, weighted.lnR, 
                                variable)

mfunction[c("studyID", "env.type", "pH.level", "ecosystem", "Warming.technique",
           "irrigation.status", "magnitude.of.warming", "warming.duration")] <-
  lapply(mfunction[c("studyID", "env.type", "pH.level", "ecosystem", "Warming.technique",
                    "irrigation.status","magnitude.of.warming","warming.duration")], factor)
sapply(mfunction, class)

# Rename and reorder the factor levels
mfunction$env.type <- factor(mfunction$env.type,
                            levels = c("semi-arid", "subhumid"),
                            labels = c("Semi-arid", "Subhumid"))

mfunction$pH.level <- factor(mfunction$pH.level,
                            levels = c("Acidic", "Neutral", "Alkaline"),
                            labels = c("Acidic", "Neutral", "Alkaline"))

mfunction$magnitude.of.warming <- factor(mfunction$magnitude.of.warming,
                                        levels = c("< 2", "> 2"),
                                        labels = c("Low", "High"))

mfunction$warming.duration <- factor(mfunction$warming.duration,
                                    levels = c("<=2", "2-5", ">=5"),
                                    labels = c("Short", "Medium", "Long"))

mfunction$irrigation.status <- factor(mfunction$irrigation.status,
                                     levels = c("yes", "no"),
                                     labels = c("Irrigated", "Non-irrigated"))

(pred_rank_activity <- 
  var_importance(mfunction) + ggtitle("Predictors of microbial activity") +
  theme(plot.title = element_text(hjust = 0.5, size = 14)) +
  labs(y =  "Variable importance score") +
  scale_x_discrete(labels = c("Ecosystem type", "Irrigation", "Warming duration",
                              "Soil pH", "Warming methods", "Climate region",
                              "Warming magnitude")) +
  theme(panel.grid = element_blank()))



##################
# Soil Respiration
##################

total.respiration <- mfunction %>% filter(variable == "Total respiration")


tresp_ecosystem <- bootstrap_mean_ci(data = total.respiration,
                                        cat_var = "ecosystem",
                                        num_var = "LRR")
tresp_ecosystem <- tresp_ecosystem %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                                    lci_per = ((exp(lower_ci) - 1) * 100),
                                                    uci_per = ((exp(upper_ci) - 1) * 100))

(tresp_ecosystem_plot <-
  ggplot(tresp_ecosystem, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
    geom_text(aes(x = category, y = 39, label = n), hjust = 0)+
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Ecosystem types", y = NULL, title = "Soil Respiration") +
    scale_y_continuous(limits = c(-10, 40)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.title = element_text(hjust = 0.5, size = 14),
          plot.margin = margin(5,0,0,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 1.5, y = -6, label = "Ecosystem\ntype") +
    coord_flip())


tresp_envtype <- bootstrap_mean_ci(data = total.respiration,
                                 cat_var = "env.type",
                                 num_var = "LRR")
tresp_envtype <- tresp_envtype %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                      lci_per = ((exp(lower_ci) - 1) * 100),
                                      uci_per = ((exp(upper_ci) - 1) * 100))

(tresp_envtype_plot <- 
    ggplot(tresp_envtype, aes(category, mean_per)) + 
    geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
    geom_text(aes(x = category, y = 39, label = n), hjust = 0)+
    geom_hline(yintercept = 0, linetype = "dotted") +
    geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                  width = 0, linewidth = 0.7,
                  position = position_dodge(width = 0.35)) +
    labs(x = "Environment Types", y = NULL) +
    scale_y_continuous(limits = c(-10, 40)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 1.5, y = -6, label = "Climate\nregion") +
    coord_flip())



tresp_technique <- bootstrap_mean_ci(data = total.respiration,
                                        cat_var = "Warming.technique",
                                        num_var = "LRR")

tresp_technique <- tresp_technique %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                                    lci_per = ((exp(lower_ci) - 1) * 100),
                                                    uci_per = ((exp(upper_ci) - 1) * 100))

(tresp_technique_plot <-
  ggplot(tresp_technique, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
    geom_text(aes(x = category, y = 39, label = n), hjust = 0)+
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Warming Methods", y = NULL) +
    scale_y_continuous(limits = c(-10, 40)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 2, y = -6, label = "Warming\nmethods") +
    coord_flip())


tresp_ph <- bootstrap_mean_ci(data = total.respiration,
                                 cat_var = "pH.level",
                                 num_var = "LRR")
tresp_ph <- tresp_ph %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                      lci_per = ((exp(lower_ci) - 1) * 100),
                                      uci_per = ((exp(upper_ci) - 1) * 100))

(tresp_ph_plot <-
  ggplot(tresp_ph, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
    geom_text(aes(x = category, y = 39, label = n), hjust = 0)+
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
    labs(x = "Magnitude", y = NULL) +
    scale_y_continuous(limits = c(-10, 40)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  + 
    annotate("text", x = 2, y = -6, label = "Soil pH") +
    coord_flip())


tresp_magnitude <- bootstrap_mean_ci(data = total.respiration,
                                        cat_var = "magnitude.of.warming",
                                        num_var = "LRR")

tresp_magnitude <- tresp_magnitude %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                                    lci_per = ((exp(lower_ci) - 1) * 100),
                                                    uci_per = ((exp(upper_ci) - 1) * 100))

(tresp_magnitude_plot <-
  ggplot(tresp_magnitude, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
    geom_text(aes(x = category, y = 39, label = n), hjust = 0)+
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Magnitude", y = NULL) +
    scale_y_continuous(limits = c(-10, 40)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 1.5, y = -6, label = "Warming\nmagnitude") +
    coord_flip())


tresp_duration <- bootstrap_mean_ci(data = total.respiration,
                                       cat_var = "warming.duration",
                                       num_var = "LRR")

tresp_duration <- tresp_duration %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                                  lci_per = ((exp(lower_ci) - 1) * 100),
                                                  uci_per = ((exp(upper_ci) - 1) * 100))

(tresp_duration_plot <-
  ggplot(tresp_duration, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
    geom_text(aes(x = category, y = 39, label = n), hjust = 0)+
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Ecosystem types", y = NULL) +
    scale_y_continuous(limits = c(-10, 40)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(5,5,5,5),
          axis.title.y = element_blank())  + 
    annotate("text", x = 2, y = -6, label = "Warming\nduration") +
    coord_flip())



tresp_irrigation <- bootstrap_mean_ci(data = total.respiration,
                                    cat_var = "irrigation.status",
                                    num_var = "LRR")
tresp_irrigation <- tresp_irrigation %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                            lci_per = ((exp(lower_ci) - 1) * 100),
                                            uci_per = ((exp(upper_ci) - 1) * 100))

(tresp_irrigation_plot <- 
    ggplot(tresp_irrigation, aes(category, mean_per)) + 
    geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
    geom_text(aes(x = category, y = 39, label = n), hjust = 0)+
    geom_hline(yintercept = 0, linetype = "dotted") +
    geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                  width = 0, linewidth = 0.7,
                  position = position_dodge(width = 0.35)) +
    labs(x = "Irrigation", y = "Warming effect size (%)") +
    scale_y_continuous(limits = c(-10, 40)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          plot.margin = margin(0,0,5,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 1.5, y = -6, label = "Irrigation") +
    coord_flip())




############################
# Soil Microbial Respiration
############################

microbial.respiration <- mfunction %>% filter(variable == "Microbial respiration")


mresp_ecosystem <- bootstrap_mean_ci(data = microbial.respiration,
                                        cat_var = "ecosystem",
                                        num_var = "LRR")
mresp_ecosystem <- mresp_ecosystem %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                                    lci_per = ((exp(lower_ci) - 1) * 100),
                                                    uci_per = ((exp(upper_ci) - 1) * 100))

(mresp_ecosystem_plot <- 
  ggplot(mresp_ecosystem, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 599, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Ecosystem types", y = NULL, title = "Microbial respiration") +
    scale_y_continuous(limits = c(-200, 600)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.title = element_text(hjust = 0.5, size = 14),
          plot.margin = margin(5,0,0,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 1.5, y = -150, label = "Ecosystem\ntype") +
    coord_flip())

mresp_envtype <- bootstrap_mean_ci(data = microbial.respiration,
                                 cat_var = "env.type",
                                 num_var = "LRR")
mresp_envtype <- mresp_envtype %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                      lci_per = ((exp(lower_ci) - 1) * 100),
                                      uci_per = ((exp(upper_ci) - 1) * 100))

(mresp_envtype_plot <- 
    ggplot(mresp_envtype, aes(category, mean_per)) + 
    geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
    geom_text(aes(x = category, y = 599, label= n, hjust = 0)) +
    geom_hline(yintercept = 0, linetype = "dotted") +
    geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                  width = 0, linewidth = 0.7,
                  position = position_dodge(width = 0.35)) +
    labs(x = "Environment Types", y = NULL) +
    scale_y_continuous(limits = c(-200, 600)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 1.5, y = -150, label = "Climate\nregion") +
    coord_flip())



mresp_technique <- bootstrap_mean_ci(data = microbial.respiration,
                                        cat_var = "Warming.technique",
                                        num_var = "LRR")

mresp_technique <- mresp_technique %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                                    lci_per = ((exp(lower_ci) - 1) * 100),
                                                    uci_per = ((exp(upper_ci) - 1) * 100))

(mresp_technique_plot <- 
  ggplot(mresp_technique, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 599, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Warming Methods", y = NULL) +
    scale_y_continuous(limits = c(-200, 600)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 2, y = -130, label = "Warming\nmethods") +
    coord_flip())

mresp_ph <- bootstrap_mean_ci(data = microbial.respiration,
                                 cat_var = "pH.level",
                                 num_var = "LRR")
mresp_ph <- mresp_ph %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                      lci_per = ((exp(lower_ci) - 1) * 100),
                                      uci_per = ((exp(upper_ci) - 1) * 100))

(mresp_ph_plot <-
  ggplot(mresp_ph, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 599, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "pH Levels", y = NULL) +
    scale_y_continuous(limits = c(-200, 600)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 2, y = -150, label = "Soil pH") +
    coord_flip())

mresp_magnitude <- bootstrap_mean_ci(data = microbial.respiration,
                                        cat_var = "magnitude.of.warming",
                                        num_var = "LRR")

mresp_magnitude <- mresp_magnitude %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                                    lci_per = ((exp(lower_ci) - 1) * 100),
                                                    uci_per = ((exp(upper_ci) - 1) * 100))

(mresp_magnitude_plot <- 
  ggplot(mresp_magnitude, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 599, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Magnitude", y = NULL) +
    scale_y_continuous(limits = c(-200, 600)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 1.5, y = -130, label = "Warming\nmagnitude") +
    coord_flip())



mresp_duration <- bootstrap_mean_ci(data = microbial.respiration,
                                       cat_var = "warming.duration",
                                       num_var = "LRR")

mresp_duration <- mresp_duration %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                                  lci_per = ((exp(lower_ci) - 1) * 100),
                                                  uci_per = ((exp(upper_ci) - 1) * 100))
mresp_duration$category <- factor(mresp_duration$category,
                                  levels = c("Long", "Medium", "Short"))


(mresp_duration_plot <-
  ggplot(mresp_duration, aes(category, mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(x = category, y = 599, label= n, hjust = 0)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Duration", y = NULL) +
    scale_y_continuous(limits = c(-200, 600)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.ticks = element_blank(),
          plot.margin = margin(0,0,0,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 2, y = -130, label = "Warming\nduration") +
    scale_x_discrete(drop = FALSE) +
    coord_flip())

mresp_irrigation <- bootstrap_mean_ci(data = microbial.respiration,
                                    cat_var = "irrigation.status",
                                    num_var = "LRR")
mresp_irrigation <- mresp_irrigation %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                            lci_per = ((exp(lower_ci) - 1) * 100),
                                            uci_per = ((exp(upper_ci) - 1) * 100))

(mresp_irrigation_plot <- 
    ggplot(mresp_irrigation, aes(category, mean_per)) + 
    geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
    geom_text(aes(x = category, y = 599, label= n, hjust = 0)) +
    geom_hline(yintercept = 0, linetype = "dotted") +
    geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                  width = 0, linewidth = 0.7,
                  position = position_dodge(width = 0.35)) +
    labs(x = "Irrigation", y = "Warming effect Size (%)") +
    scale_y_continuous(limits = c(-200, 600)) +
    theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
          legend.position = "top",
          legend.title = element_blank(),
          plot.margin = margin(0,0,5,0),
          axis.title.y = element_blank())  +
    annotate("text", x = 1.5, y = -150, label = "Irrigation") +
    coord_flip())


# overall effects of warming on microbial activity

overall_effect_activity <- as.data.frame(bootstrap_mean_ci(data = mfunction,
                                                  cat_var = "variable",
                                                  num_var = "LRR"))



overall_effect_activity <- overall_effect_activity %>% mutate(mean_per = ((exp(mean) - 1) * 100),
                                            lci_per = ((exp(lower_ci) - 1) * 100),
                                            uci_per = ((exp(upper_ci) - 1) * 100))

(overall_activity_plot <-
  ggplot(overall_effect_activity, aes(factor(category, 
                                           levels = c ("Oxidases","N-hydrolysis",
                                                       "C-hydrolysis", "C&N-hydrolysis",
                                                      "Microbial respiration", 
                                                      "Total respiration")),
                                    mean_per)) + 
  geom_point(size = 3.0, position = position_dodge(width = 0.35)) + theme_classic(base_size = 14) +
  geom_text(aes(label= n, vjust = 2)) +
  geom_hline(yintercept = 0, linetype = "dotted") +
  geom_errorbar(aes(ymin = lci_per, ymax = uci_per),
                width = 0, linewidth = 0.7,
                position = position_dodge(width = 0.35)) +
  labs(x = "Microbial activity", y = "Warming effect size (%)", title = "Microbial activity") +
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
        legend.position = "top",
        legend.title = element_blank(),
        plot.title = element_text(hjust = 0.5, size = 14),
        axis.title.y = element_blank())  + coord_flip())


# meta diagonistics and funnel plots
# Heterogeneity table, per response variable, both datasets
het <- rbind(
  transform(meta_diagnostics(mbiomass,  group_var = "variable"), dataset = "Abundance"),
  transform(meta_diagnostics(mfunction, group_var = "variable"), dataset = "Activity")
)

het$egger_p[het$k < 10]         <- NA   # don't report underpowered Egger tests
het$egger_intercept[het$k < 10] <- NA
het

# Funnel plots at the dataset level
f_ab <- funnel_plot(mbiomass)  + ggtitle("Microbial Abundance")
f_ac <- funnel_plot(mfunction) + ggtitle("Microbial Activity")


# Figures

(fig2 <- f_ab | f_ac) +
  plot_annotation(tag_levels = "a")

(fig3 <- pred_rank_mbiomass + pred_rank_activity +
    plot_annotation(tag_levels = "a") +
  plot_layout(guides = "collect") &
  theme(plot.margin = margin(5,5,5,5),
        axis.text = element_text(size = 14),
        axis.title = element_text(size = 14),
        plot.tag.position = c(0.03, 0.96)))

(fig4 <- overall_biomass_plot + overall_activity_plot + 
  plot_annotation(tag_levels = "a") +
  plot_layout(guides = "collect") &
  theme(plot.margin = margin(5,5,5,5),
        axis.text = element_text(size = 14),
        axis.title = element_text(size = 14),
        plot.tag.position = c(0.03, 0.96)))
 
(fig5_a <- tbiomass_ecosystem_plot / tbiomass_envtype_plot / tbiomass_magnitude_plot / tbiomass_duration_plot / 
  tbiomass_technique_plot / tbiomass_ph_plot /tbiomass_irrigation_plot +
  plot_layout(guides = "collect") &
  theme(plot.margin = margin(0,0,0,0)))

(fig5_b <- mbc_ecosystem_plot / mbc_envtype_plot / mbc_magnitude_plot / mbc_duration_plot / 
    mbc_technique_plot / mbc_ph_plot / mbc_irrigation_plot +
    plot_layout(guides = "collect") &
    theme(plot.margin = margin(0,0,0,0)))

(fig5 <- fig5_a | fig5_b)


(fig6 <-
  tresp_ecosystem_plot / tresp_envtype_plot / tresp_magnitude_plot / tresp_duration_plot / 
  tresp_technique_plot / tresp_ph_plot /tresp_irrigation_plot +
  plot_layout(guides = "collect") &
  theme(plot.margin = margin(0,5,0,0)))



# supplemental figures

(S1_a <- bacteria_ecosystem_plot / bacteria_envtype_plot / bacteria_magnitude_plot / bacteria_duration_plot / 
    bacteria_technique_plot / bacteria_ph_plot / bacteria_irrigation_plot +
    plot_layout(guides = "collect") &
    theme(plot.margin = margin(0,0,0,0)))

(S1_b <- fungi_ecosystem_plot / fungi_envtype_plot / fungi_magnitude_plot / fungi_duration_plot / 
    fungi_technique_plot / fungi_ph_plot / fungi_irrigation_plot +
    plot_layout(guides = "collect") &
    theme(plot.margin = margin(0,0,0,0)))

(S1 <- S1_a | S1_b)

(S2_a <- 
  Gpos_ecosystem_plot / Gpos_envtype_plot / Gpos_magnitude_plot / Gpos_duration_plot / 
  Gpos_technique_plot / Gpos_ph_plot /Gpos_irrigation_plot +
  plot_layout(guides = "collect") &
  theme(plot.margin = margin(0,0,0,0)))

(S2_b <- 
    Gneg_ecosystem_plot / Gneg_envtype_plot / Gneg_magnitude_plot / Gneg_duration_plot / 
    Gneg_technique_plot / Gneg_ph_plot /Gneg_irrigation_plot +
    plot_layout(guides = "collect") &
    theme(plot.margin = margin(0,0,0,0)))

(S2 <- S2_a | S2_b)

(S3 <- 
    mresp_ecosystem_plot / mresp_envtype_plot / mresp_magnitude_plot / mresp_duration_plot / 
    mresp_technique_plot / mresp_ph_plot /mresp_irrigation_plot +
    plot_layout(guides = "collect") &
    theme(plot.margin = margin(0,5,0,0)))


# save graphs
setwd("~/Desktop/Meta_analysis_final/Plots/")

ggsave("Fig2.pdf", fig2, width = 12, height = 5,
       units = "in", scale  = 1, dpi = 300)
ggsave("Fig3.pdf", fig3, width = 12, height = 6,
       units = "in", scale  = 1)
ggsave("Fig4.pdf", fig4, width = 10, height = 6,
       units = "in", scale = 1)
ggsave("Fig5.pdf", fig5, width = 10, height = 12,
       units = "in", scale = 1)
ggsave("Fig6.pdf", fig6, width = 8, height = 12,
       units = "in", scale = 1)


ggsave("FigS1.pdf", S1, width = 10, height = 12,
       units = "in", scale = 1)
ggsave("FigS2.pdf", S2, width = 10, height = 12,
       units = "in", scale = 1)
ggsave("FigS3.pdf", S3, width = 8, height = 12,
       units = "in", scale = 1)




