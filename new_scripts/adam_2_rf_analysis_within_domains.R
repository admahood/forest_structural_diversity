pkg_dir <- "/scratch/project_2016646/r_pkgs"
if(!dir.exists(pkg_dir)) dir.create(pkg_dir)
.libPaths(c(pkg_dir, .libPaths()))
libpath <- .libPaths()[1]

# trying to do a good random forest analysis - within sites
library(tidyverse)
library(ranger)
# library(randomForest)
library(sf)
library(terra)
library(tidymodels)
library(pdp)
library(ggpubr)
library(ggrepel)
# library(topomicro)
library(purrr)

set.seed(123)

lut_vars <- c("mean.max.canopy.ht"="Structure",
              "rumple"="Structure",
              "map"="Climate", "mat"="Climate",
              "deepgap.fraction"="Structure", 
              "latitude"="Site", "site"="Site", 
              'days_since_change' = 'Site',
              "tmax"="Climate", 
              "tmin"="Climate",
              "vertcv"="Structure",
              "entropy"="Structure",
              "gfp"="Structure",
              "vai"="Structure",
              'nspp_native' = "Community",
              'shannon_native' = 'Community',
              "folded_aspect"="Site",
              "slope" = "Site",
              "nlcd_plot_des_main" = "Site",
              "minelev"="Site")

lut_vars1 <- c("tmax"="C. Tmax", 
               "tmin"="D. Tmin",
               'days_since_change' = "TSC",
               "map"="A. MAP", 
               "mat"="B. MAT",
               "latitude"="E. Latitude", 
               "folded_aspect"="F. Folded Aspect",
               "slope" = "G. Slope",
               "nlcd_plot_des_main" = "H. NLCD",
               "minelev"="I. Elevation",
               "vertcv"="J. VertCV",
               "entropy"="K. Entropy",
               "gfp"="L. GFP",
               "vai"="M. VAI",
               "deepgap.fraction"="N. DeepGap Fraction", 
               "mean.max.canopy.ht"="O. Avg Max Canopy Ht",
               "rumple"="P. Rumple",
               'nspp_native' = "Q. Native Richness",
               'shannon_native' = 'R. Native Diversity')

lut_vars2 <- c("tmax"="C. Tmax", 
               "map"="A. MAP", 
               "mat"="B. MAT",
               "latitude"="E. Latitude", 
               "slope" = "D. Slope",
               "entropy"="F. Entropy",
               "mean.max.canopy.ht"="G. Avg Max Canopy Ht",
               "rumple"="H. Rumple",
               'nspp_native' = "I. Native Richness")

# dnew <- read_csv('output/insitu_and_lidar_all_in_one_final_5_31_2023.csv')

d <- read_csv('data/data_with_climate_norms.csv') |>
  mutate(i_cat = as.factor(i_cat)) |>
  dplyr::select(-days_since_change)

hyperparams <- read_csv('output/hyperparamters_among_site.csv')

# get rid of some sites


# listing out the predictors
predlist <- c("mean.max.canopy.ht","rumple",  "map", "mat",# "days_since_change",
                  "deepgap.fraction", "latitude", "tmax",
                  "tmin", "vertCV","entropy","GFP","VAI", "nspp_native", "shannon_native",
                  "folded_aspect","minElev", "slope")  |> str_to_lower()


resp <- c("rel_cover_exotic","rer", 'i_cat')
# higly correlated (r>80) vars: ,"q25.aop ","VCI.AOP.aop ""max.canopy.ht.aop", "cover.fraction.aop","vert.sd.aop","top.rugosity.aop",


# big random forest function ===================================================

drf <- d |>
  dplyr::select(plotID, site, domainID, i_cat, all_of(predlist), rer, rel_cover_exotic) |>
  dplyr::mutate(i_cat = ifelse(i_cat == '1', 1, 0)) |>
  dplyr::group_by(domainID, plotID, site) |>
  dplyr::summarise_all(mean, na.rm=T) |>
  dplyr::ungroup() |>
  dplyr::mutate(i_cat = ifelse(i_cat > 0, 1, 0) |> as.factor()) |>
  na.omit()

# how many sites/domains/plots

drf |>
  dplyr::group_by(domainID) |>
  dplyr::mutate(n_domain = n())|>
  dplyr::ungroup() |>
  dplyr::select(domainID, site, plotID, n_domain) |>
  dplyr::group_by(domainID, site, n_domain) |>
  dplyr::summarise(n_site=n()) |>
  dplyr::ungroup()  |>
  readr::write_csv('output/number_of_plots_rf.csv')



mod_form_pi <- as.formula(paste("i_cat ~", paste(predlist, collapse = " + ")))
mod_form_ir <- as.formula(paste("rer ~", paste(predlist, collapse = " + ")))
mod_form_ii <- as.formula(paste("rel_cover_exotic ~", paste(predlist, collapse = " + ")))


# functions ====================================================================
get_impz <- function(rs_obj){
  df_imp <- rs_obj$imps_pi |>  bind_rows() |> mutate(respo = 'A. P(Invasion)') |>
    bind_rows(rs_obj$imps_ii |> bind_rows() |> mutate(respo = 'C. Rel. Cover Non-Natives')) |>
    bind_rows(rs_obj$imps_ir |> bind_rows() |> mutate(respo = 'B. Rel. Richness Non-Natives'))
}

holdout_results_pi <- function(splits, mod_form){
  rf_fit <-
    rand_forest(trees = 15000,
                mtry = 10, min_n = 3) %>%
    set_engine("ranger") %>%
    set_mode("classification") %>%
    set_args(sample.fraction = 0.582) |>
    fit(formula = mod_form, data = analysis(splits))
  
  holdout <- assessment(splits)
  res <- broom::augment(rf_fit, new_data = holdout)
  acc <- yardstick::accuracy(res, truth = as.character(mod_form[2]), .pred_class)
  acc
}

holdout_results_rr <- function(splits, mod_form){
  rf_fit <-
    rand_forest(trees = 15000, mtry=11, min_n = 4) %>%
    set_engine("ranger") %>%
    set_mode("regression") %>%
    set_args(sample.fraction = 0.793) |>
    fit(formula = mod_form, data = analysis(splits))
  
  holdout <- assessment(splits)
  res <- broom::augment(rf_fit, new_data = holdout)
  rsq <- yardstick::rsq(res, truth = as.character(mod_form)[2], .pred)
  
  
  # Return the assessment data set with the additional columns
  rsq
}
holdout_results_ri <- function(splits, mod_form){
  rf_fit <-
    rand_forest(trees = 15000, mtry = 12, min_n=2) %>%
    set_engine("ranger") %>%
    set_mode("regression") %>%
    set_args(sample.fraction = 0.874) |>
    fit(formula = mod_form, data = analysis(splits))
  
  holdout <- assessment(splits)
  res <- broom::augment(rf_fit, new_data = holdout)
  rsq <- yardstick::rsq(res, truth = as.character(mod_form)[2], .pred)
  
  
  # Return the assessment data set with the additional columns
  rsq
}

fit_mods_c <- function(splits, mod_form){
  rf_mod <- 
    rand_forest(trees = 15000, mtry = 10, min_n = 3) %>% 
    set_engine("ranger", importance = 'permutation') %>% 
    set_args(sample.fraction = 0.582) |>
    set_mode("classification")
  rf_fit <- 
    rf_mod %>% 
    fit(mod_form, data = analysis(splits))
}

fit_mods_rr <- function(splits, mod_form){
  rf_mod <- 
    rand_forest(trees = 15000, mtry = 11, min_n = 4) %>% 
    set_engine("ranger", importance = 'permutation') |>
    set_args(sample.fraction = 0.793) %>% 
    set_mode("regression")
  rf_fit <- 
    rf_mod %>% 
    fit(mod_form, data = analysis(splits))
}
fit_mods_ri <- function(splits, mod_form){
  rf_mod <- 
    rand_forest(trees = 15000, mtry = 12, min_n = 2) %>% 
    set_engine("ranger", importance = 'permutation') |>
    set_args(sample.fraction = 0.874) %>% 
    set_mode("regression")
  rf_fit <- 
    rf_mod %>% 
    fit(mod_form, data = analysis(splits))
}

get_imps <- function(fit) {
  as_tibble(fit$fit$variable.importance, rownames = 'var')
}

get_r2z <- function(rs_obj){
  bind_rows(
    rs_obj$results_ii |> bind_rows() |> dplyr::select(est = .estimate) |> mutate(respo = "C. RANN", metric = 'R2'),
    rs_obj$results_ir |> bind_rows() |> dplyr::select(est = .estimate) |> mutate(respo = "B. RRNN", metric = 'R2'),
    rs_obj$results_pi |> bind_rows() |> dplyr::select(est = .estimate) |> mutate(respo = "A. P(I)", metric = 'Acc.'))
}
# doing the stuff ==============================================================

by_site_list <- list()

sytes <- unique(drf$domainID)
# sytes <- unique(drf$domainID)

skiplist <- list()
sksk <- 1
c <- 1
for(i in 1:length(sytes)){
  
  syte <- sytes[i]
  dddd <- drf |> dplyr::filter(domainID == syte)
  print(nrow(dddd))
  
  invaded <- pull(dddd, i_cat) |> table() |> as.data.frame() |>
    dplyr::filter(Var1 == 1) |> pull(Freq)
  print(paste('invaded:', invaded))
  
  if(nrow(dddd) >= 40 & invaded > 5){
    rs_obj <- group_vfold_cv(dddd, group = plotID, v=10)
    
    rs_obj$fits_pi <- map(rs_obj$splits, fit_mods_c, mod_form_pi)
    rs_obj$fits_ii <- map(rs_obj$splits, fit_mods_ri, mod_form_ii)
    rs_obj$fits_ir <- map(rs_obj$splits, fit_mods_rr, mod_form_ir)
    
    
    rs_obj$imps_pi <- map(rs_obj$fits_pi, get_imps)
    rs_obj$imps_ii <- map(rs_obj$fits_ii, get_imps)
    rs_obj$imps_ir <- map(rs_obj$fits_ir, get_imps)
    
    rs_obj$results_pi <- map(rs_obj$splits, holdout_results_pi, mod_form_pi)
    rs_obj$results_ii <- map(rs_obj$splits, holdout_results_ri, mod_form_ii)
    rs_obj$results_ir <- map(rs_obj$splits, holdout_results_rr, mod_form_ir)
    
    by_site_list[[c]] <- rs_obj
    c <- c+1
  }else{
    print('skipped')
    skiplist[[sksk]] <- dddd
    names(skiplist)[sksk] <- syte
    sksk <- sksk+1
    }
}

# save(by_site_list, file = "within_site_rfs_5fold.rda")
save(by_site_list, file = "within_domain_rfs_10fold_n40.rda")

# importance plot ==============================================================
# load("within_site_rfs.rda")
# load("within_site_rfs_5fold.rda")
load("within_domain_rfs_10fold_n40.rda")

domain_metrics <- d |>
  dplyr::select(site = domainID, plotID, rer, rel_cover_exotic, invaded) |>
  dplyr::mutate(invaded = ifelse(invaded == "invaded", 1, 0)) |>
  dplyr::group_by(site) |>
  dplyr::summarise(ir = mean(rer),
                   ii = mean(rel_cover_exotic),
                   pi = mean(invaded),
                   n=length(unique(plotID))) |>
  dplyr::mutate(inv = ifelse(pi < 0.25 , 'light invasion', 'invaded'))


pfw <- lapply(by_site_list, get_impz) |>
  bind_rows()|>
  group_by(respo, var) |>
  summarise(mean = mean(value),
            sd = sd(value)) |>
  ungroup() |>
  mutate(mean = ifelse(mean <0, 0, mean)) |>
  mutate(cat = lut_vars[var],
         cat = forcats::fct_relevel(cat, c("Climate", "Site", "Structure", "Community")),
         var = ifelse(var == "folded_aspect", 'aspect', var),
         var = ifelse(var == "tmin", 'Tmin', var),
         var = ifelse(var == "tmax", 'Tmax', var),
         var = ifelse(var == "minelev", 'Elevation', var),
         var = ifelse(var == "mean.max.canopy.ht", 'Max Height', var),
         var = ifelse(var == "deepgap.fraction", 'dgf', var),
         var = ifelse(var == 'nspp_native', "N Rich", var),
         var = ifelse(var == 'days_since_change', 'TSC', var),
         var = ifelse(var == 'shannon_native', "N Div", var),
         var = ifelse(nchar(var) == 3, str_to_upper(var), str_to_title(var)),
         var = ifelse(var == "Vertcv", 'Vert CV', var),
         var = fct_reorder2(var, mean, cat))|>
  dplyr::mutate(respo = str_replace_all(respo, "A\\. ", ""),
                respo = str_replace_all(respo, "B\\. ", ""),
                respo = str_replace_all(respo, "C\\. ", "") |>
                  str_replace_all("Cover", "Abundance") |>
                  forcats::fct_relevel(c("P(Invasion)", 'Rel. Richness Non-Natives',
                                         "Rel. Abundance Non-Natives"))) |>
  ggplot(aes(y=var)) +
  geom_bar(aes(x=mean, fill = cat), stat= 'identity' , color = 'black') +
  facet_wrap(~respo, scales = 'free_x', nrow =1, ncol=3) +
  ggtitle("A. Variable Importance for Within-Domain Models") +
  scale_fill_brewer(palette = "Dark2") +
  theme_bw() +
  scale_x_continuous(breaks = pretty_breaks(n=3)) +
  xlab('Permutational Importance') +
  theme(axis.title.y = element_blank(),
        # axis.text.x = element_blank(),
        # axis.title.x = element_blank(),
        # axis.ticks.x = element_blank(),
        legend.position = 'none',
        legend.title = element_blank(),
        legend.background = element_rect(fill = NA),
        legend.justification = c(1,0));pfw

# ggsave("output/within_site_importance.png", width = 7, height = 7)

# r2 plot ======================================================================
namezzz <- c()
for(i in 1:5) namezzz[i] <- by_site_list[[i]]$splits[[1]]$data$domainID |> unique()

d_r2w <- lapply(by_site_list, get_r2z) |>
  set_names(namezzz) |>
  bind_rows(.id = 'domain') |>
  na.omit()|>
  mutate(panel = 'Accuracy') |>
  dplyr::filter(domain != 'D19')

summary_r2w <- d_r2w |>
  group_by(domain, respo, metric) |>
  summarise(mean = mean(est),
            sd = sd(est)) |>
  ungroup() |>
  dplyr::mutate_if(is.numeric, round, 3) |>
  dplyr::rename(response = respo) |>
  dplyr::mutate(value = str_c(mean, " (", sd, ")")) |>
  dplyr::select(-mean, -sd) |>
  tidyr::pivot_wider(names_from = c(response, metric), values_from = value)

readr::write_csv(summary_r2w, file = 'output/within_site_r2.csv')


p_r2w <- d_r2w |>
  ggplot(aes(x=respo, y=est, fill = metric)) +
  geom_boxplot() +
  facet_grid(panel~domain) +
  ggtitle("_") +
  theme_bw() + 
  ylab("Estimate") +
  ggtitle("B. Accuracy for Within-Domain Models") +
  xlab("_") +
  scale_y_continuous(limits = c(0,1)) +
  theme(axis.title.y = element_blank(),
        axis.title.x = element_text(color = 'white'),
        # title = element_text(color = 'white'),
        legend.background = element_rect(fill=NA),
        legend.position = c(0,0),
        legend.justification = c(0,0)); p_r2w


ggarrange(pfw, p_r2w, ncol = 1, nrow = 2) 
ggsave("output/new_imp_fig_bottom.png", width =12, height = 10, bg = 'white')

# getting the pdps =============================================================

rf_fit <- list()
pdplist <- list()
cc <- 1

for(bs in 1:length(by_site_list)){
  
  oooo <- by_site_list[[bs]]
  for(i in 1:nrow(oooo)){
    rf_fit$pi <- oooo$fits_pi[[i]]
    rf_fit$ir <- oooo$fits_ir[[i]]
    rf_fit$ii <- oooo$fits_ii[[i]]
    
    splits <- oooo$splits[[i]]
    ssss <- analysis(splits) |> pull(domainID) |> unique()
    for(j in 1:length(rf_fit)){
      preds <- predlist
      for(k in 1:length(preds)){
          pdplist[[cc]] <- 
            pdp::partial(rf_fit[[j]],
                         approx = FALSE,
                         grid.resolution = 30,
                         train = analysis(splits),
                         pred.var = preds[k]) |>
            mutate(rep = as.character(i),
                   name = preds[k],
                   response = names(rf_fit)[j],
                   site = ssss) |>
            dplyr::rename(value = 1)
        cc <- cc +1
    print(paste(preds[k], names(rf_fit)[j], i, ssss))
      }
    }
  }
}

# turning the result into a df =================================================
lapply(pdplist, function(x)dplyr::mutate(x, value = as.numeric(value))) |>
  bind_rows() |>
  write_csv('data/pdp_df_new_bydomain.csv')

# get the invasion level by site/domain

pdp_df <- readr::read_csv('data/pdp_df_new_bydomain.csv') |> 
  dplyr::mutate(response = case_when(
    response == 'ii' ~ 'Rel. Abundance NN',
    response == 'ir' ~ 'Rel. Richness NN',
    response == 'pi' ~ "P(Invasion)"),
    type = lut_vars[name]) |>
  dplyr::left_join(domain_metrics)

# plotting the pdps ============================================================

p_pdp <- pdp_df |>
  filter(n>40) |> # seeing how things change if we exclude domains with different numbers of sites
  group_by(site, rep, name, response) |>
  mutate(#value = scale(value),
         yhat = scale (yhat),
         ) |>
  na.omit() |>
  ungroup() |>
  filter(name %in% c('rumple', 'entropy', 'nspp_native', 'mean.max.canopy.ht')) |>
  mutate(name = case_when(
    name == 'rumple' ~ 'Rumple',
    name == 'entropy' ~ 'Entropy',
    name == 'nspp_native' ~ "Native Richness",
    name == 'mean.max.canopy.ht' ~ "Max Canopy Height") |>
      fct_relevel(c('Entropy', "Rumple", "Max Canopy Height", "Native Richness"))) |>
  dplyr::mutate(response = forcats::fct_relevel(response,
                                    c('P(Invasion)',
                                      "Rel. Richness NN",
                                      "Rel. Abundance NN"))) |>
  ggplot(aes(x=value, y=yhat)) +
  geom_line(aes(group = paste(site,rep), color = site),
            alpha = 0.2, key_glyph = 'rect') +
  # geom_smooth(
  #    color = 'black',
  #    se=F) +
  geom_hline(yintercept = 0, lty = 3) +
  facet_grid(response~name, scales = 'free') +
  ylab("Predicted Response (Scaled Values)") +
  xlab("Predictor Variable") +
  scale_y_continuous(limits = c(-3, 3)) +
  scale_color_brewer(palette = "Dark2", name = "Domain") +
  theme_bw()+ 
  guides(colour = guide_legend(nrow = 1)) +
  ggtitle('C. Partial Dependence') +
  theme(legend.title = element_blank(),
        axis.ticks = element_blank(),
        legend.position = 'bottom',#' c(.95,0.05),
        legend.justification = c(.95,0.05)); p_pdp
ggsave(filename = 'output/within_domain_pdps.png', width = 8, height = 6, bg = 'white')

ggarrange(pfw, p_r2w, ncol = 1, nrow = 2, widths = c(3,1)) |>
  ggarrange(p_pdp, nrow = 2, ncol = 1, heights = c(3, 3)) 

ggsave(filename = 'output/within_domain_all_n40.png', width = 12, height = 15, bg = 'white')


