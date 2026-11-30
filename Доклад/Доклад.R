# Библиотеки и прочие настройки
library(VIM)
library(mice)
library(dplyr)
library(tidyr)

if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
  setwd(dirname(rstudioapi::getSourceEditorContext()$path))
}

# Гиперпараметры
K_NEIGHBORS <- 5
MAXIT       <- 10
N_REPEATS   <- 10
RATES       <- c(0.10, 0.30)
DATASETS    <- c(wine = 1, cancer = 2)

seed_for <- function(ds_id, r) 1000 * ds_id + r

# Имена столбцов
WINE_COLS <- c(
  "alcohol", "malic_acid", "ash", "alcalinity_of_ash", "magnesium",
  "total_phenols", "flavanoids", "nonflavanoid_phenols",
  "proanthocyanins", "color_intensity", "hue",
  "od280_od315", "proline"
)

# Вспомогательные функции

load_standardized <- function(name) {
  df <- read.csv(file.path("data", paste0("data_", name, ".csv")))
  
  # Автопочинка имён: если все столбцы вида X0..Xn — переименовываем
  if (all(grepl("^X[0-9]+$", names(df)))) {
    if (name == "wine"   && ncol(df) == length(WINE_COLS))  names(df) <- WINE_COLS
    if (name == "cancer" && ncol(df) == 30)                 names(df) <- paste0("f", seq_len(30))
  }
  
  as.data.frame(scale(df))
}

amputate_mcar <- function(z, rate) {
  n <- nrow(z); m <- ncol(z)
  k <- round(rate * n * m)
  idx <- sample.int(n * m, k)
  cells <- arrayInd(idx, c(n, m))
  out <- as.matrix(z)
  out[cells] <- NA
  as.data.frame(out)
}

rmse_on_missing <- function(imputed, truth, na_mask) {
  sqrt(mean((as.matrix(imputed)[na_mask] - as.matrix(truth)[na_mask])^2))
}

impute_mean <- function(df_na) {
  for (j in seq_len(ncol(df_na))) {
    x <- df_na[[j]]
    x[is.na(x)] <- mean(x, na.rm = TRUE)
    df_na[[j]] <- x
  }
  df_na
}
# ------------------------------------
# Один прогон
run_all <- function(z, df_na, seed) {
  truth   <- as.matrix(z)
  na_mask <- is.na(as.matrix(df_na))
  
  st <- system.time(res_mean <- impute_mean(df_na))
  t_mean <- as.numeric(st["elapsed"])
  r_mean <- rmse_on_missing(res_mean, truth, na_mask)
  
  st <- system.time(res_knn <- VIM::kNN(df_na, k = K_NEIGHBORS, imp_var = FALSE))
  t_knn <- as.numeric(st["elapsed"])
  r_knn <- rmse_on_missing(res_knn, truth, na_mask)
  
  st <- system.time({
    imp <- mice(df_na, m = 1, maxit = MAXIT,
                method = rep("norm.predict", ncol(df_na)),
                printFlag = FALSE, seed = seed)
    res_mice <- complete(imp, 1)
  })
  t_mice <- as.numeric(st["elapsed"])
  r_mice <- rmse_on_missing(res_mice, truth, na_mask)
  
  data.frame(
    method = c("mean", "KNN", "MICE"),
    rmse   = c(r_mean, r_knn, r_mice),
    time_s = c(t_mean, t_knn, t_mice)
  )
}

# Основной цикл
all_results <- list(); k <- 0

for (ds in names(DATASETS)) {
  z     <- load_standardized(ds)
  ds_id <- unname(DATASETS[ds])
  
  for (rate in RATES) {
    for (r in seq_len(N_REPEATS)) {
      seed <- seed_for(ds_id, r)
      set.seed(seed)
      df_na <- amputate_mcar(z, rate)
      
      out <- run_all(z, df_na, seed)
      out$dataset <- ds; out$rate <- rate; out$repeat_id <- r
      
      k <- k + 1; all_results[[k]] <- out
    }
  }
}
results_long <- bind_rows(all_results)

# Агрегируем
summary_tbl <- results_long %>%
  pivot_wider(names_from = method, values_from = c(rmse, time_s), names_sep = "_") %>%
  group_by(dataset, rate) %>%
  summarise(
    RMSE_mean      = mean(rmse_mean),
    RMSE_KNN       = mean(rmse_KNN),
    RMSE_MICE      = mean(rmse_MICE),
    time_KNN       = mean(time_s_KNN),
    time_MICE      = mean(time_s_MICE),
    ratio_MICE_KNN = time_MICE / time_KNN,
    .groups = "drop"
  ) %>%
  arrange(dataset, rate)

cat("\nИтоговая таблица\n")
print(summary_tbl)

# MICE + правила Рубина
cat("\n MICE m=1 vs m=5 + Rubin \n")
set.seed(1001)

wine_z    <- load_standardized("wine")
wine_na30 <- amputate_mcar(wine_z, 0.30)

imp1 <- complete(
  mice(wine_na30, m = 1, maxit = MAXIT,
       method = rep("norm.predict", ncol(wine_na30)),
       printFlag = FALSE, seed = 1001),
  1
)
fit1 <- lm(flavanoids ~ 1, data = imp1)

imp5 <- mice(wine_na30, m = 5, maxit = MAXIT,
             method = "pmm", printFlag = FALSE, seed = 1001)
pooled <- pool(with(imp5, lm(flavanoids ~ 1)))

rubin_tbl <- data.frame(
  approach  = c("m = 1, norm.predict", "m = 5, pmm + Rubin"),
  estimate  = c(coef(fit1)[1],                    pooled$pooled$estimate[1]),
  std_error = c(sqrt(vcov(fit1)[1, 1]),           pooled$pooled$std.error[1])
)
print(rubin_tbl)

# Сохранение
write.csv(summary_tbl, "results_summary.csv", row.names = FALSE)
cat("\nСохранено:", file.path(getwd(), "results_summary.csv"), "\n")

