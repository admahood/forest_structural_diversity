# caret workflow for the continental model
pkg_dir <- "/scratch/project_2016646/r_pkgs"
if(!dir.exists(pkg_dir)) dir.create(pkg_dir)
.libPaths(c(pkg_dir, .libPaths()))
libpath <- .libPaths()[1]

# trying to do a good random forest analysis
library(tidyverse)
library(caret)
library(ranger)
# library(randomForest)
library(sf)
library(terra)
library(tidymodels)
library(mlr)
library(pdp)
library(ggpubr)
library(ggrepel)
# library(topomicro)
library(purrr)
library(tuneRanger)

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

lut_vars3 <- c("entropy"="Entropy",
               "mean.max.canopy.ht"="Canopy Height",
               "rumple"="Rumple",
               'nspp_native' = "Native Richness")

d<- read_csv('data/data_with_climate_norms.csv') |>
  mutate(i_cat = as.factor(i_cat)) |>
  dplyr::select(-days_since_change)


# get rid of some sites


# listing out the predictors
predlist <- c("mean.max.canopy.ht","rumple",  "MAP", "MAT", #"days_since_change",
              "deepgap.fraction", "latitude", "tmax",
              "tmin", "vertCV","entropy","GFP","VAI", "nspp_native", "shannon_native",
              "folded_aspect","minElev", "slope") |> str_to_lower() 


resp <- c("rel_cover_exotic","rer", 'i_cat')
# higly correlated (r>80) vars: ,"q25.aop ","VCI.AOP.aop ""max.canopy.ht.aop", "cover.fraction.aop","vert.sd.aop","top.rugosity.aop",


# data for random forest =======================================================

drf <- d |>
  dplyr::select(plotID, site,i_cat, all_of(predlist), rer, rel_cover_exotic) |>
  dplyr::mutate(i_cat = ifelse(i_cat == '1', 1, 0)) |>
  dplyr::group_by(plotID, site) |>
  dplyr::summarise_all(mean, na.rm=T) |>
  dplyr::ungroup() |>
  dplyr::mutate(i_cat = ifelse(i_cat > 0, 1, 0) |> as.factor()) |>
  na.omit()
# dplyr::select(-days_since_change)

# parameter tuning =============================================================
if(!file.exists('output/hyperparameters.rda')){
  pi_task <- makeClassifTask(data = drf |> dplyr::select(i_cat, all_of(predlist)),
                             target = 'i_cat')
  # estimateTimeTuneRanger(pi_task)
  pi_res = tuneRanger(pi_task, measure = list(multiclass.brier), num.trees = 1000, 
                      num.threads = 2, iters = 70, save.file.path = NULL)
  pip <- pi_res$recommended.pars
  
  # invasion rate
  ir_task <- makeRegrTask(data = drf |> dplyr::select(rer, all_of(predlist)),
                          target = 'rer')
  # estimateTimeTuneRanger(ir_task)
  ir_res = tuneRanger(ir_task, num.trees = 1000, 
                      num.threads = 2, iters = 70, save.file.path = NULL)
  pir <- ir_res$recommended.pars
  # invasion impact
  ii_task <- makeRegrTask(data = drf |> dplyr::select(rel_cover_exotic, all_of(predlist)),
                          target = 'rel_cover_exotic')
  # estimateTimeTuneRanger(ii_task)
  ii_res = tuneRanger(ii_task, num.trees = 1000, 
                      num.threads = 2, iters = 70, save.file.path = NULL)
  iip <- ii_res$recommended.pars
  
  save(pip, pir, iip, file = 'output/hyperparameters.rda')
}else{
  load('output/hyperparameters.rda')
}

# hyperparameter table
bind_rows(
  iip |> as_tibble() |> dplyr::select(1:3) |> mutate(mod = 'RANN'),
  pir |> as_tibble()|> dplyr::select(1:3) |> mutate(mod = 'RRNN'),
  pip |> as_tibble()|> dplyr::select(1:3) |> mutate(mod = 'Invasion')
)|> write_csv('output/hyperparamters_among_site.csv')

# setting formulas =============================================================
mod_form_pi <- as.formula(paste("i_cat ~", paste(predlist, collapse = " + ")))
mod_form_ir <- as.formula(paste("rer ~", paste(predlist, collapse = " + ")))
mod_form_ii <- as.formula(paste("rel_cover_exotic ~", paste(predlist, collapse = " + ")))

# thanks to https://rstudio-pubs-static.s3.amazonaws.com/868139_8b884a6b86fa4081981d2efe5218f6f6.html
# setting up 
repeat_cv <- trainControl(method='repeatedcv', number=5, repeats=3)

## Set seed for reproducibility
set.seed(123)


# invasion =====================================================================
## Split the data so that we use 70% of it for training
train_index <- createDataPartition(y=drf$i_cat, p=0.7, list=FALSE)

## Subset the data
training_set <- drf[train_index, ]
testing_set <- drf[-train_index, ]

## Train a random forest model
pi_forest <- train(
  
  # Formula. We are using all variables to predict Species
  mod_form_pi, 
  
  # Source of data; remove the Species variable
  data=training_set, 
  
  # `rf` method for random forest
  method='rf', 
  
  # Add repeated cross validation as trControl
  trControl=repeat_cv,
  
  # Accuracy to measure the performance of the model
  metric='Accuracy')

## Print out the details about the model
pi_forest$finalModel

## Generate predictions
y_hats <- predict(
  
  ## Random forest object
  object=pi_forest, 
  
  ## Data to use for predictions; remove the Species
  newdata=testing_set)

## Print the accuracy
pi_accuracy <- mean(y_hats == testing_set$i_cat)*100

# rrnn =====================================================================
## Split the data so that we use 70% of it for training
train_index <- createDataPartition(y=drf$rer, p=0.7, list=FALSE)

## Subset the data
training_set <- drf[train_index, ]
testing_set <- drf[-train_index, ]

## Train a random forest model
ir_forest <- train(
  
  # Formula. We are using all variables to predict Species
  mod_form_ir, 
  
  # Source of data; remove the Species variable
  data=training_set, 
  
  # `rf` method for random forest
  method='rf', 
  
  # Add repeated cross validation as trControl
  trControl=repeat_cv,
  
  # Accuracy to measure the performance of the model
  metric='RMSE')

## Print out the details about the model
ir_forest$finalModel

## Generate predictions
y_hats <- predict(
  
  ## Random forest object
  object=ir_forest, 
  
  ## Data to use for predictions; remove the Species
  newdata=testing_set)

## Print the accuracy
ir_r2 <- cor(y_hats,testing_set$rel_cover_exotic)^2 ## R2
ir_rmse <- sqrt(sum((y_hats-testing_set$rel_cover_exotic)^2)/length(y_hats)) ## RMSE 

# rann =====================================================================
## Split the data so that we use 70% of it for training
train_index <- createDataPartition(y=drf$rel_cover_exotic, p=0.7, list=FALSE)

## Subset the data
training_set <- drf[train_index, ]
testing_set <- drf[-train_index, ]

## Train a random forest model
ii_forest <- train(
  
  # Formula. We are using all variables to predict Species
  mod_form_ii, 
  
  # Source of data; remove the Species variable
  data=training_set, 
  
  # `rf` method for random forest
  method='rf', 
  
  # Add repeated cross validation as trControl
  trControl=repeat_cv,
  
  # Accuracy to measure the performance of the model
  metric='RMSE')

## Print out the details about the model
ii_forest$finalModel

## Generate predictions
y_hats <- predict(
  
  ## Random forest object
  object=ii_forest, 
  
  ## Data to use for predictions; remove the Species
  newdata=testing_set)

## Print the accuracy
ii_r2 <- cor(y_hats,testing_set$rel_cover_exotic)^2 ## R2
ii_rmse <- sqrt(sum((y_hats-testing_set$rel_cover_exotic)^2)/length(y_hats)) ## RMSE 


# var importance ===============================================================

df_imp <- varImp(ii_forest, scale=FALSE)$importance |>
  as_tibble(rownames = 'var') |>
  dplyr::mutate(respo = 'Rel. Abundance Non-Natives') |>
  bind_rows(varImp(ir_forest, scale=FALSE)$importance |>
              as_tibble(rownames = 'var') |>
              dplyr::mutate(respo = 'Rel. Richness Non-Natives'))|>
  bind_rows(varImp(pi_forest, scale=FALSE)$importance |>
              as_tibble(rownames = 'var') |>
              dplyr::mutate(respo = "P(Invasion)")) |>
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
         var = fct_reorder2(var, Overall, cat),
         respo = fct_relevel(respo, c("P(Invasion)", 'Rel. Richness Non-Natives',
                                      "Rel. Abundance Non-Natives")))

pf <- df_imp |>
  ggplot(aes(x=Overall, y=var, fill = cat)) +
  geom_bar(stat = 'identity', color = 'black') +
  facet_wrap(~respo, scales = 'free_x') +
  scale_fill_brewer(palette = "Dark2") +
  ggtitle("A. Variable Importance and Accuracy for Continental Models") +
  xlab('Permutational Importance') +
  scale_x_continuous(breaks = pretty_breaks(n=3)) +
  theme_bw() +
  theme(axis.title.y = element_blank(),
        # axis.text.x = element_blank(),
        # axis.title.x = element_blank(),
        # axis.ticks.x = element_blank(),
        legend.position = c(.99,0.01),
        legend.title = element_blank(),
        legend.background = element_rect(fill = NA),
        legend.justification = c(1,0))

# pdps =========================================================================

rf_fit <- list(ii_forest)
pdplist <- list()
cc <- 1
preds <- predlist
for(k in 1:length(preds)){
    pdplist[[cc]] <- 
      pdp::partial(ii_forest,
                   approx = TRUE,
                   grid.resolution = 30,
                   train = training_set,
                   pred.var = preds[k]) |>
      dplyr::mutate(,
             name = preds[k],
             response = 'RANN') |>
      dplyr::rename(value = 1)
    cc <- cc +1
  print(paste(preds[k], names(rf_fit)[j], i))
}

lapply(pdplist, function(x)dplyr::mutate(x, value = as.numeric(value))) |>
  bind_rows() |>
  # filter(response == 'pi') |>
  # group_by(response, name, value) |>
  # summarise(yhat = mean(yhat)) |>
  # ungroup() |>
  # group_by(response) |>
  # mutate(yhat= scale(yhat) |> as.numeric()) |>
  # ungroup() |>
  ggplot(aes(x=value, y=yhat,# group = rep, 
             color = response)) +
  # geom_line(aes(#group=rep
  #               )) +
  geom_line() +
  scale_color_brewer(palette = "Set1") +
  facet_wrap(~name, scales = 'free_x')

