# =============================================================================
# 00_functions.R  (simulation1/R_thesis)
# 공통 함수: 패키지, 자료 준비, 분산분석·단순주효과(셀 평균 대비 검정), 표·그림 저장, 그래프
# 설정은 00_config.R 에서 바꿈 (이 파일은 고치지 않아도 됨)
#
# ── 분산분석 계산 방식 ────────────────────────────────────────────────────────
#   반복 단위 자료(조건당 약 1000개)의 3원 완전요인 모형을 셀 평균 모형으로 계산
#   효과 검정 = 셀 평균의 대비 L·μ = 0 에 대한 F 검정 (오차항: 전체 모형의 MSE, df = N − 27)
#     SS_H = (Lμ̂)ᵀ (L D Lᵀ)⁻¹ (Lμ̂),  D = diag(1/n_cell),  F = (SS_H / q) / MSE
#   주효과·상호작용 = 가중하지 않은 주변평균 비교 → 반복 수가 조건마다 달라도 Type III 분산분석과 같음
#   단순주효과·단순상호작용·쌍별 비교도 같은 식 (L 만 다름), 오차항은 전체 모형의 MSE (pooled error)
#   η² = SS_H / SS_전체,  편η² = SS_H / (SS_H + SS_오차)
# =============================================================================

if (!file.exists("R_thesis/00_config.R"))
  stop("작업 디렉토리를 simulation1/ 로 맞춘 뒤 실행하세요. 현재: ", getwd())
source("R_thesis/00_config.R", encoding = "UTF-8")

for (pkg in c("dplyr", "tidyr", "ggplot2", "scales", "ragg")) {
  if (!requireNamespace(pkg, quietly = TRUE))
    install.packages(pkg, repos = "https://cran.rstudio.com/")
}
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

DATA_DIR <- file.path(OUT_DIR, "data")
FIG_DIR  <- file.path(OUT_DIR, "figures")
TAB_DIR  <- file.path(OUT_DIR, "tables")
for (d in c(DATA_DIR, FIG_DIR, TAB_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# 1. 설계 요인
# =============================================================================
fmt_level <- function(x) ifelse(abs(x) < 1e-9, "0", sprintf("%.1f", x))
SF_LEVELS   <- unname(SF_GAP_LABEL[as.character(IV1)])
INT_LEVELS  <- fmt_level(sort(IV2))
MEAN_LEVELS <- fmt_level(sort(IV3))

FACTOR_COL <- c(sf = "f_sf", int = "f_int", mean = "f_mean")
FACTOR_LAB <- c(sf = LAB$sf, int = LAB$int, mean = LAB$mean)
PANEL_COL  <- setdiff(c("int", "mean"), PANEL_ROW)

add_factors <- function(df) {
  df %>% mutate(f_sf   = factor(unname(SF_GAP_LABEL[as.character(sf4)]), levels = SF_LEVELS),
                f_int  = factor(fmt_level(interval), levels = INT_LEVELS),
                f_mean = factor(fmt_level(mean),     levels = MEAN_LEVELS))
}

sim1_code <- function(sf4, interval, mean) {
  sprintf("%d%d%d%d", match(sf4, IV1), match(interval, IV2), match(mean, IV3), NORMAL_DIGIT)
}

# 전치: 인접 경계모수 쌍 중 하나라도 b_k ≥ b_{k+1}
flag_transposed <- function(df) df$b1 >= df$b2 | df$b2 >= df$b3 | df$b3 >= df$b4

# 수렴하고 b1~b4 가 유한한 반복 + 오차 열
prepare_reps <- function(df) {
  df <- df %>% filter(converged %in% TRUE, is.finite(b1), is.finite(b2), is.finite(b3), is.finite(b4))
  for (k in 1:4) {
    e <- df[[paste0("b", k)]] - df[[paste0("b", k, "_true")]]
    df[[paste0("err_b", k)]] <- e
    df[[paste0("sq_b", k)]]  <- e^2
    df[[paste0("abs_b", k)]] <- abs(e)
  }
  df$transposed <- as.numeric(flag_transposed(df))
  add_factors(df)
}

# =============================================================================
# 2. 분산분석 (셀 평균 대비 검정)
# =============================================================================
anova_fit <- function(df, dv) {
  d <- data.frame(f_sf = df$f_sf, f_int = df$f_int, f_mean = df$f_mean, y = df[[dv]])
  d <- d[is.finite(d$y), ]
  lev  <- list(sf = levels(d$f_sf), int = levels(d$f_int), mean = levels(d$f_mean))
  grid <- expand.grid(f_sf = lev$sf, f_int = lev$int, f_mean = lev$mean, stringsAsFactors = FALSE)
  key  <- factor(paste(d$f_sf, d$f_int, d$f_mean, sep = "|"),
                 levels = paste(grid$f_sf, grid$f_int, grid$f_mean, sep = "|"))
  n <- as.numeric(table(key))
  if (any(n < 2)) stop(sprintf("[%s] 반복이 2개 미만인 조건이 있어 분산분석을 할 수 없습니다: %s",
                               dv, paste(levels(key)[n < 2], collapse = ", ")))
  mu  <- as.numeric(tapply(d$y, key, mean))
  ssw <- as.numeric(tapply(d$y, key, function(v) sum((v - mean(v))^2)))
  SSE <- sum(ssw); df_e <- sum(n) - length(n)
  list(dv = dv, lev = lev, grid = grid, n = n, mu = mu, N = sum(n),
       SSE = SSE, df_e = df_e, MSE = SSE / df_e,
       SST = SSE + sum(n * (mu - mean(d$y))^2))
}

# 요인별 행렬: "C" = 대비(수준 간 차이), "avg" = 평균, 수준 이름 = 그 수준 고정, 숫자 벡터 = 직접 지정
spec_matrix <- function(s, levels) {
  k <- length(levels)
  if (is.numeric(s)) return(matrix(s, nrow = 1))
  if (identical(s, "C"))   return(cbind(diag(k - 1), -1))
  if (identical(s, "avg")) return(matrix(1 / k, 1, k))
  m <- matrix(0, 1, k); m[1, match(s, levels)] <- 1
  if (!any(m != 0)) stop("알 수 없는 수준: ", s)
  m
}
# 셀 순서: 채점함수 간격이 가장 빠르게 바뀜 (expand.grid) → L = mean ⊗ int ⊗ sf
build_L <- function(fit, sf = "avg", int = "avg", mean = "avg") {
  kronecker(spec_matrix(mean, fit$lev$mean),
            kronecker(spec_matrix(int, fit$lev$int), spec_matrix(sf, fit$lev$sf)))
}
test_L <- function(fit, L) {
  est <- as.numeric(L %*% fit$mu)
  V   <- L %*% (t(L) / fit$n)
  SS  <- as.numeric(t(est) %*% solve(V, est))
  q   <- nrow(L)
  Fv  <- SS / q / fit$MSE
  data.frame(SS = SS, df1 = q, df2 = fit$df_e, MS = SS / q, F = Fv,
             p = pf(Fv, q, fit$df_e, lower.tail = FALSE),
             eta2 = SS / fit$SST, peta2 = SS / (SS + fit$SSE))
}
# 1 자유도 대비의 추정값·표준오차·t
est_L <- function(fit, L) {
  est <- as.numeric(L %*% fit$mu)
  se  <- sqrt(fit$MSE * as.numeric(L %*% (t(L) / fit$n)))
  data.frame(est = est, se = se, t = est / se, df = fit$df_e,
             p = 2 * pt(-abs(est / se), fit$df_e))
}

TERMS <- list(sf = "sf", int = "int", mean = "mean",
              `sf:int` = c("sf", "int"), `sf:mean` = c("sf", "mean"), `int:mean` = c("int", "mean"),
              `sf:int:mean` = c("sf", "int", "mean"))
term_label <- function(term) paste(FACTOR_LAB[TERMS[[term]]], collapse = " × ")

term_spec <- function(factors) {
  s <- list(sf = "avg", int = "avg", mean = "avg")
  for (f in factors) s[[f]] <- "C"
  s
}
anova_effects <- function(fit) {
  bind_rows(lapply(names(TERMS), function(tm) {
    s <- term_spec(TERMS[[tm]])
    cbind(term = tm, test_L(fit, build_L(fit, s$sf, s$int, s$mean)))
  }))
}
is_sig <- function(row) nrow(row) == 1 && row$p < ALPHA && row$peta2 >= MIN_PETA2

# =============================================================================
# 3. 후속분석 (채점함수 간격 중심, 3원 분산분석)
#   삼원상호작용 유의  → 단순주효과: 경계모수 간격 × 문항 심각도 9개 조합마다 채점함수 간격의 효과
#                      단순상호작용: 문항 심각도 수준마다 채점함수 × 경계모수 간격,
#                                    경계모수 간격 수준마다 채점함수 × 문항 심각도
#   채점함수 포함 이원상호작용만 유의 → 상대 변인 수준마다 채점함수 간격의 단순주효과
#   채점함수 주효과만 유의 → 채점함수 간격 사후검정 (쌍별 비교)
#   다중비교 교정 (P_ADJUST): 같은 묶음(family) 안에서 — 단순주효과 묶음, 쌍별 비교는 한 조건 안의 3쌍
# =============================================================================
pairwise_sf <- function(fit, int = "avg", mean = "avg") {
  lv <- fit$lev$sf; cmb <- combn(length(lv), 2)
  out <- bind_rows(lapply(seq_len(ncol(cmb)), function(j) {
    v <- numeric(length(lv)); v[cmb[1, j]] <- 1; v[cmb[2, j]] <- -1
    cbind(level_a = lv[cmb[1, j]], level_b = lv[cmb[2, j]], est_L(fit, build_L(fit, v, int, mean)))
  }))
  out$p_adj <- p.adjust(out$p, P_ADJUST)
  out
}

# 쌍별 비교 결과 → 문자 표시 (같은 문자를 공유하면 차이가 유의하지 않음)
cld_letters <- function(levels, means, pw) {
  ord <- levels[order(means, decreasing = TRUE)]
  nonsig <- function(a, b) {
    r <- pw[(pw$level_a == a & pw$level_b == b) | (pw$level_a == b & pw$level_b == a), ]
    nrow(r) == 0 || r$p_adj[1] >= ALPHA
  }
  k <- length(ord)
  subsets <- list()
  for (m in seq_len(2^k - 1)) {
    s <- ord[bitwAnd(m, 2^(0:(k - 1))) > 0]
    ok <- length(s) == 1 || all(combn(s, 2, function(x) nonsig(x[1], x[2])))
    if (ok) subsets[[length(subsets) + 1]] <- s
  }
  maximal <- Filter(function(s) !any(vapply(subsets, function(t) length(t) > length(s) && all(s %in% t), logical(1))), subsets)
  maximal <- maximal[order(vapply(maximal, function(s) min(match(s, ord)), numeric(1)))]
  lets <- setNames(rep("", k), ord)
  for (i in seq_along(maximal)) for (g in maximal[[i]]) lets[g] <- paste0(lets[g], letters[i])
  lets[levels]
}

followup_between <- function(fit, eff) {
  row <- function(tm) eff[eff$term == tm, ]
  res <- list(type = "none", sme = NULL, pairs = NULL, sint = NULL, note = "")
  lv <- fit$lev
  if (is_sig(row("sf:int:mean"))) {
    res$type <- "three_way"
    cmb <- expand.grid(int = lv$int, mean = lv$mean, stringsAsFactors = FALSE)
    res$sme <- bind_rows(lapply(seq_len(nrow(cmb)), function(i)
      cbind(int = cmb$int[i], mean = cmb$mean[i], test_L(fit, build_L(fit, "C", cmb$int[i], cmb$mean[i])))))
    res$sme$p_adj <- p.adjust(res$sme$p, P_ADJUST)
    res$pairs <- bind_rows(lapply(seq_len(nrow(cmb)), function(i)
      cbind(int = cmb$int[i], mean = cmb$mean[i], pairwise_sf(fit, cmb$int[i], cmb$mean[i]))))
    s1 <- bind_rows(lapply(lv$mean, function(m)
      cbind(effect = "sf:int", at_factor = "mean", at = m, test_L(fit, build_L(fit, "C", "C", m)))))
    s2 <- bind_rows(lapply(lv$int, function(i)
      cbind(effect = "sf:mean", at_factor = "int", at = i, test_L(fit, build_L(fit, "C", i, "C")))))
    s1$p_adj <- p.adjust(s1$p, P_ADJUST); s2$p_adj <- p.adjust(s2$p, P_ADJUST)
    res$sint <- bind_rows(s1, s2)
    res$note <- "삼원상호작용 유의 → 단순주효과(9개 조합) + 단순상호작용(문항 심각도별 채점함수×경계모수 간격, 경계모수 간격별 채점함수×문항 심각도)"
    return(res)
  }
  two <- c("sf:int", "sf:mean")[c(is_sig(row("sf:int")), is_sig(row("sf:mean")))]
  if (length(two)) {
    res$type <- "two_way"
    res$sme <- bind_rows(lapply(two, function(tm) {
      m <- setdiff(TERMS[[tm]], "sf")
      out <- bind_rows(lapply(lv[[m]], function(l) {
        s <- list(int = "avg", mean = "avg"); s[[m]] <- l
        cbind(effect = tm, at_factor = m, at = l, test_L(fit, build_L(fit, "C", s$int, s$mean)))
      }))
      out$p_adj <- p.adjust(out$p, P_ADJUST)
      out
    }))
    res$pairs <- bind_rows(lapply(two, function(tm) {
      m <- setdiff(TERMS[[tm]], "sf")
      bind_rows(lapply(lv[[m]], function(l) {
        s <- list(int = "avg", mean = "avg"); s[[m]] <- l
        cbind(effect = tm, at_factor = m, at = l, pairwise_sf(fit, s$int, s$mean))
      }))
    }))
    res$note <- sprintf("채점함수 포함 이원상호작용 유의 (%s) → 상대 변인 수준별 채점함수 간격의 단순주효과",
                        paste(vapply(two, term_label, ""), collapse = ", "))
    return(res)
  }
  if (is_sig(row("sf"))) {
    res$type  <- "main"
    res$pairs <- pairwise_sf(fit)
    res$note  <- "채점함수 간격 주효과만 유의 → 사후검정(쌍별 비교)"
    return(res)
  }
  res$note <- "채점함수 간격의 주효과·상호작용 모두 유의하지 않음 → 후속분석 없음"
  res
}

# =============================================================================
# 4. 사원혼합분산분석 (추정 모형 = 개체내 2수준, 반복 = 개체)
#   개체내 요인이 2수준이면 혼합분산분석은 다음 두 3원 분산분석과 같음 (F·p·편η² 동일)
#     개체간 효과        : 두 모형 점수의 평균 m = (GPCM + NRM) / 2 의 분산분석   (SS × 2 로 표기)
#     모형이 들어간 효과 : 차이 d = NRM − GPCM 의 분산분석                       (SS ÷ 2 로 표기)
#       모형 주효과 = d 의 전체 평균(가중하지 않음) = 0 검정, 모형 × A = d 에서 A 의 효과
# =============================================================================
mixed_anova <- function(pairs_df) {
  fb <- anova_fit(pairs_df %>% mutate(m = (y_gpcm + y_nrm) / 2), "m")
  fw <- anova_fit(pairs_df %>% mutate(d = y_nrm - y_gpcm), "d")
  btw <- anova_effects(fb) %>% mutate(source = vapply(term, term_label, ""), SS = SS * 2, MS = MS * 2,
                                      part = "개체간")
  win <- bind_rows(
    cbind(term = "model", test_L(fw, build_L(fw))),
    anova_effects(fw) %>% mutate(term = paste0("model:", term))) %>%
    mutate(source = ifelse(term == "model", LAB$model,
                           paste(LAB$model, vapply(sub("^model:", "", term), function(t)
                             if (t == "model") "" else term_label(t), ""), sep = " × ")),
           SS = SS / 2, MS = MS / 2, part = "개체내")
  err <- data.frame(part = c("개체간", "개체내"), source = c("오차(개체간)", "오차(개체내)"),
                    term = c("error_between", "error_within"),
                    SS = c(fb$SSE * 2, fw$SSE / 2), df1 = c(fb$df_e, fw$df_e),
                    MS = c(fb$MSE * 2, fw$MSE / 2))
  list(fb = fb, fw = fw,
       table = bind_rows(btw %>% select(part, source, term, SS, df1, MS, F, p, peta2),
                         err[1, ],
                         win %>% select(part, source, term, SS, df1, MS, F, p, peta2),
                         err[2, ]))
}

# 모형이 들어간 유의한 효과 중 최고차 효과마다: 그 효과의 다른 변인 수준 조합별로 모형 차이(NRM − GPCM) 검정
followup_mixed <- function(mx) {
  tab <- mx$table %>% filter(part == "개체내", !grepl("^error", term))
  sig_terms <- tab$term[tab$p < ALPHA & tab$peta2 >= MIN_PETA2]
  factors_of <- function(tm) if (tm == "model") character(0) else TERMS[[sub("^model:", "", tm)]]
  highest <- Filter(function(tm) !any(vapply(setdiff(sig_terms, tm), function(o)
    all(factors_of(tm) %in% factors_of(o)) && length(factors_of(o)) > length(factors_of(tm)), logical(1))),
    sig_terms)
  if (!length(highest)) return(list(highest = character(0), sme = NULL))
  sme <- bind_rows(lapply(highest, function(tm) {
    fs  <- factors_of(tm)
    cmb <- if (length(fs)) expand.grid(mx$fw$lev[fs], stringsAsFactors = FALSE) else data.frame(dummy = 1)
    out <- bind_rows(lapply(seq_len(nrow(cmb)), function(i) {
      s <- list(sf = "avg", int = "avg", mean = "avg")
      for (f in fs) s[[f]] <- cmb[[f]][i]
      e <- est_L(mx$fw, build_L(mx$fw, s$sf, s$int, s$mean))
      g <- est_L(mx$fb, build_L(mx$fb, s$sf, s$int, s$mean))$est
      data.frame(effect = tm, sf = if ("sf" %in% fs) s$sf else "", int = if ("int" %in% fs) s$int else "",
                 mean = if ("mean" %in% fs) s$mean else "",
                 gpcm = g - e$est / 2, nrm = g + e$est / 2, diff = e$est, se = e$se,
                 t = e$t, df = e$df, p = e$p)
    }))
    out$p_adj <- p.adjust(out$p, P_ADJUST)
    out
  }))
  list(highest = highest, sme = sme)
}

# =============================================================================
# 5. 표 저장 (UTF-8 BOM CSV — 엑셀에서 한글이 깨지지 않음, 한글 프로그램으로 복사 가능)
# =============================================================================
fmt_p <- function(p) ifelse(is.na(p), "", ifelse(p < .001, "<.001", sub("^0", "", sprintf("%.3f", p))))
sig_mark <- function(p) ifelse(is.na(p), "", ifelse(p < .001, "***", ifelse(p < .01, "**", ifelse(p < .05, "*", "n.s."))))

save_table <- function(df, subdir, name) {
  dir.create(file.path(TAB_DIR, subdir), recursive = TRUE, showWarnings = FALSE)
  path <- file.path(TAB_DIR, subdir, paste0(name, ".csv"))
  con <- file(path, open = "wb"); writeBin(as.raw(c(0xEF, 0xBB, 0xBF)), con); close(con)
  suppressWarnings(write.table(df, path, sep = ",", row.names = FALSE, append = TRUE,
                               fileEncoding = "UTF-8", qmethod = "double"))
  invisible(path)
}

fmt_anova_table <- function(eff, fit) {
  bind_rows(
    eff %>% transmute(`변동원` = vapply(term, term_label, ""), SS = round(SS, 4), df = df1,
                      MS = round(MS, 4), F = round(F, 2), `유의` = sig_mark(p), p = fmt_p(p),
                      `η²` = round(eta2, 4), `편η²` = round(peta2, 4)),
    data.frame(`변동원` = c("오차", "전체"), SS = round(c(fit$SSE, fit$SST), 4), df = c(fit$df_e, fit$N - 1),
               MS = c(round(fit$MSE, 4), NA), check.names = FALSE))
}

fmt_sme <- function(sme) {
  if (is.null(sme) || !nrow(sme)) return(NULL)
  lab_at <- function(r) {
    if (!is.null(r$int) && !is.na(r$int) && !is.null(r$mean))
      return(sprintf("%s = %s, %s = %s", LAB$int, r$int, LAB$mean, r$mean))
    sprintf("%s = %s", FACTOR_LAB[[r$at_factor]], r$at)
  }
  sme$`조건` <- vapply(seq_len(nrow(sme)), function(i) lab_at(sme[i, , drop = FALSE]), "")
  out <- sme %>% transmute(`조건`, `효과` = if ("effect" %in% names(sme)) vapply(effect, term_label, "") else LAB$sf,
                           SS = round(SS, 4), df1, df2, F = round(F, 2), p = fmt_p(p),
                           `교정 p` = fmt_p(p_adj), `유의(교정)` = sig_mark(p_adj), `편η²` = round(peta2, 4))
  out
}

fmt_pairs <- function(pw, scale = 1) {
  if (is.null(pw) || !nrow(pw)) return(NULL)
  at <- if (all(c("int", "mean") %in% names(pw))) sprintf("%s = %s, %s = %s", LAB$int, pw$int, LAB$mean, pw$mean)
        else if ("at_factor" %in% names(pw)) sprintf("%s = %s", FACTOR_LAB[pw$at_factor], pw$at) else "전체"
  data.frame(`조건` = at, `비교` = sprintf("%s %s vs %s", LAB$sf, pw$level_a, pw$level_b),
             `평균 차이(분석 척도)` = round(pw$est * scale, 4), SE = round(pw$se * scale, 4), t = round(pw$t, 2),
             df = pw$df, p = fmt_p(pw$p), `교정 p` = fmt_p(pw$p_adj), `유의(교정)` = sig_mark(pw$p_adj),
             check.names = FALSE)
}

# =============================================================================
# 6. 그래프 공통
# =============================================================================
PT <- ggplot2::.pt   # mm → pt 변환 (geom_text 크기)

theme_thesis <- function() {
  theme_bw(base_size = FONT_PT, base_family = FONT_FAMILY) +
    theme(axis.text  = element_text(size = FONT_PT - 1, colour = "black"),
          axis.title = element_text(size = FONT_PT),
          strip.text = element_text(size = FONT_PT, margin = margin(3, 3, 3, 3)),
          strip.background = element_rect(fill = "grey92", colour = "grey40"),
          legend.text = element_text(size = FONT_PT), legend.title = element_text(size = FONT_PT),
          legend.position = "bottom", legend.key.width = unit(1.4, "cm"),
          panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "grey90"),
          plot.margin = margin(4, 8, 4, 4))
}

save_fig <- function(p, subdir, name, height_cm, width_cm = FIG_WIDTH_CM) {
  dir.create(file.path(FIG_DIR, subdir), recursive = TRUE, showWarnings = FALSE)
  ggsave(file.path(FIG_DIR, subdir, paste0(name, ".png")), p, width = width_cm, height = height_cm,
         units = "cm", dpi = DPI, device = ragg::agg_png, bg = "white")
}

# 흑백 인쇄용 계열 (명도·선 모양·점 모양이 모두 다름)
SERIES_STYLE <- data.frame(
  colour   = c("black", "grey40", "grey62", "black"),
  linetype = c("solid", "dashed", "dotted", "dotdash"),
  shape    = c(16, 17, 15, 1),
  stringsAsFactors = FALSE)
# levels: 계열 전체 목록 (그림에 일부만 있어도 계열마다 같은 모양이 유지되도록 전체를 넘김)
series_scales <- function(levels, name = NULL) {
  st <- SERIES_STYLE[seq_along(levels), ]
  list(scale_colour_manual(values = setNames(st$colour, levels), name = name),
       scale_linetype_manual(values = setNames(st$linetype, levels), name = name),
       scale_shape_manual(values = setNames(st$shape, levels), name = name))
}

facet_3x3 <- function() {
  lab_row <- function(x) paste0(FACTOR_LAB[[PANEL_ROW]], " = ", x)
  lab_col <- function(x) paste0(FACTOR_LAB[[PANEL_COL]], " = ", x)
  facet_grid(rows = vars(.data[[FACTOR_COL[[PANEL_ROW]]]]), cols = vars(.data[[FACTOR_COL[[PANEL_COL]]]]),
             labeller = labeller(.rows = lab_row, .cols = lab_col))
}
H_3X3 <- 15.5   # 3×3 그림 높이 (cm)
H_1X3 <- 8.5    # 1×3 그림 높이

pad_range <- function(v, include0 = FALSE, top = 0.12) {
  v <- v[is.finite(v)]; if (include0) v <- c(v, 0)
  r <- range(v); d <- diff(r); if (d == 0) d <- max(abs(r), 1) * 0.1
  c(r[1] - 0.06 * d, r[2] + top * d)
}

# 측정치별 그림 정보: 종속변인 → 그래프 값 (전치는 %, RMSE 는 √)
measure_info <- function(measure) {
  switch(measure,
         trans = list(lab = LAB$trans, tr = function(x) pmin(pmax(100 * x, 0), 100), scale = 100, zero = TRUE),
         bias  = list(lab = LAB$bias,  tr = identity, scale = 1, zero = TRUE),
         rmse  = if (RMSE_DV == "squared") list(lab = LAB$rmse, tr = function(x) sqrt(pmax(x, 0)), scale = NA, zero = FALSE)
                 else list(lab = LAB$mae, tr = identity, scale = 1, zero = FALSE))
}
measure_dv <- function(measure, param = NULL) {
  switch(measure, trans = "transposed", bias = paste0("err_", param),
         rmse = paste0(if (RMSE_DV == "squared") "sq_" else "abs_", param))
}

# 조건별 기술통계 (Bias = 오차 평균, RMSE = √(제곱오차 평균), 전치 = 비율)
describe_cells <- function(reps, measure, param = NULL) {
  g <- reps %>% group_by(f_sf, f_int, f_mean)
  out <- switch(measure,
    trans = g %>% summarise(n = n(), value = 100 * mean(transposed), .groups = "drop"),
    bias  = g %>% summarise(n = n(), value = mean(.data[[paste0("err_", param)]]), .groups = "drop"),
    rmse  = g %>% summarise(n = n(), value = if (RMSE_DV == "squared") sqrt(mean(.data[[paste0("sq_", param)]]))
                                             else mean(.data[[paste0("abs_", param)]]), .groups = "drop"))
  out
}

# =============================================================================
# 7. 후속분석 그림
# =============================================================================
# 셀 또는 주변평균의 추정값과 95% 신뢰구간 (전체 모형 MSE 사용)
emm_df <- function(fit, by) {
  cmb <- expand.grid(fit$lev[by], stringsAsFactors = FALSE)
  bind_rows(lapply(seq_len(nrow(cmb)), function(i) {
    s <- list(sf = "avg", int = "avg", mean = "avg")
    for (f in by) s[[f]] <- cmb[[f]][i]
    e <- est_L(fit, build_L(fit, s$sf, s$int, s$mean))
    tq <- qt(0.975, fit$df_e)
    cbind(cmb[i, , drop = FALSE], est = e$est, lo = e$est - tq * e$se, hi = e$est + tq * e$se)
  }))
}
to_factor_cols <- function(df) {
  for (f in intersect(names(df), names(FACTOR_COL)))
    df[[FACTOR_COL[[f]]]] <- factor(df[[f]], levels = list(sf = SF_LEVELS, int = INT_LEVELS, mean = MEAN_LEVELS)[[f]])
  df
}

# 문자 표시 붙이기 (by 조합마다 쌍별 비교 결과로)
add_letters <- function(em, pw, by) {
  em$letter <- ""
  keys <- if (length(by)) unique(em[by]) else data.frame(x = 1)[0, , drop = FALSE]
  if (!length(by)) {
    em$letter <- cld_letters(em$sf, em$est, pw)
    return(em)
  }
  for (i in seq_len(nrow(keys))) {
    sel <- Reduce(`&`, lapply(by, function(f) em[[f]] == keys[[f]][i]))
    psel <- Reduce(`&`, lapply(by, function(f) pw[[f]] == keys[[f]][i]))
    em$letter[sel] <- cld_letters(em$sf[sel], em$est[sel], pw[psel, ])
  }
  em
}

# 하나의 선(채점함수 간격 x) + 신뢰구간 + 문자 + 패널별 F 표기
plot_sme_lines <- function(em, info, ylab, panel = c("3x3", "1x3", "none"), facet_var = NULL, annot = NULL) {
  panel <- match.arg(panel)
  em <- em %>% mutate(y = info$tr(est), ylo = info$tr(lo), yhi = info$tr(hi)) %>% to_factor_cols()
  yr <- pad_range(c(em$ylo, em$yhi), include0 = info$zero, top = 0.3)
  p <- ggplot(em, aes(x = f_sf, y = y, group = 1)) +
    { if (info$zero) geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.4) } +
    geom_errorbar(aes(ymin = ylo, ymax = yhi), width = 0.15, linewidth = 0.5) +
    geom_line(linewidth = 0.7) + geom_point(size = 2.2) +
    geom_text(aes(y = yhi, label = letter), vjust = -0.5, size = (FONT_PT - 1) / PT, family = FONT_FAMILY) +
    coord_cartesian(ylim = yr) +
    labs(x = LAB$sf, y = ylab) + theme_thesis()
  if (panel == "3x3") p <- p + facet_3x3()
  if (panel == "1x3") p <- p + facet_grid(cols = vars(.data[[FACTOR_COL[[facet_var]]]]),
                                          labeller = labeller(.cols = function(x) paste0(FACTOR_LAB[[facet_var]], " = ", x)))
  if (!is.null(annot)) {
    annot <- to_factor_cols(annot)
    p <- p + geom_text(data = annot, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
                       hjust = -0.08, vjust = 1.4, size = (FONT_PT - 1) / PT, family = FONT_FAMILY)
  }
  p
}

# 여러 선 (단순상호작용: 조절변인 수준마다 선 하나)
plot_sint_lines <- function(em, info, ylab, line_var, facet_var, annot = NULL) {
  em <- em %>% mutate(y = info$tr(est), ylo = info$tr(lo), yhi = info$tr(hi)) %>% to_factor_cols()
  lv <- levels(em[[FACTOR_COL[[line_var]]]])
  em$series <- factor(em[[line_var]], levels = lv)
  yr <- pad_range(c(em$ylo, em$yhi), include0 = info$zero, top = 0.25)
  pd <- position_dodge(width = 0.25)
  p <- ggplot(em, aes(x = f_sf, y = y, group = series, colour = series, linetype = series, shape = series)) +
    { if (info$zero) geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.4) } +
    geom_errorbar(aes(ymin = ylo, ymax = yhi), width = 0.2, linewidth = 0.45, linetype = "solid", position = pd) +
    geom_line(linewidth = 0.75, position = pd) + geom_point(size = 2.3, position = pd) +
    series_scales(lv, FACTOR_LAB[[line_var]]) +
    facet_grid(cols = vars(.data[[FACTOR_COL[[facet_var]]]]),
               labeller = labeller(.cols = function(x) paste0(FACTOR_LAB[[facet_var]], " = ", x))) +
    coord_cartesian(ylim = yr) + labs(x = LAB$sf, y = ylab) + theme_thesis()
  if (!is.null(annot)) {
    annot <- to_factor_cols(annot)
    p <- p + geom_text(data = annot, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
                       hjust = -0.08, vjust = 1.4, size = (FONT_PT - 1) / PT, family = FONT_FAMILY)
  }
  p
}

f_label <- function(F, p_adj) sprintf("F = %s%s", formatC(F, format = "f", digits = 2, big.mark = ","),
                                      ifelse(p_adj < ALPHA, sig_mark(p_adj), " (n.s.)"))

# 3원 분산분석 결과 전체(표·그림·요약) — 한 종속변인
#   reps: 반복 자료, measure: "trans"/"bias"/"rmse", param: 경계모수, subdir: 저장 폴더 이름, title: 요약용 이름
run_between_analysis <- function(reps, measure, param, subdir, title) {
  info <- measure_info(measure)
  dv   <- measure_dv(measure, param)
  ylab <- if (measure == "bias" || measure == "rmse") paste0(info$lab, " (", param, ")") else info$lab
  fit  <- anova_fit(reps, dv)
  eff  <- anova_effects(fit)
  fu   <- followup_between(fit, eff)
  scl  <- if (is.na(info$scale)) 1 else info$scale

  # 표
  desc <- describe_cells(reps, measure, param)
  desc_tab <- desc %>% transmute(`채점함수 간격` = f_sf, `경계모수 간격` = f_int, `문항 심각도` = f_mean,
                                 `반복 수` = n, value = round(value, 4))
  names(desc_tab)[names(desc_tab) == "value"] <- info$lab
  save_table(desc_tab, subdir, "descriptive")
  save_table(fmt_anova_table(eff, fit), subdir, "anova")
  if (!is.null(fu$sme))   save_table(fmt_sme(fu$sme), subdir, "simple_main_effects")
  if (!is.null(fu$sint))  save_table(fmt_sme(fu$sint), subdir, "simple_interactions")
  if (!is.null(fu$pairs)) save_table(fmt_pairs(fu$pairs, if (is.na(info$scale)) 1 else scl), subdir, "pairwise")

  # 기술 그림 (3×3)
  dplot <- desc %>% mutate(y = value)
  yr <- pad_range(dplot$y, include0 = info$zero)
  p_desc <- if (measure == "trans") {
    ggplot(dplot, aes(x = f_sf, y = y)) +
      geom_col(width = 0.6, fill = "grey65", colour = "black", linewidth = 0.3) +
      scale_y_continuous(limits = c(0, max(100, yr[2])), expand = expansion(mult = c(0, 0.03))) +
      facet_3x3() + labs(x = LAB$sf, y = ylab) + theme_thesis()
  } else {
    ggplot(dplot, aes(x = f_sf, y = y, group = 1)) +
      { if (info$zero) geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.4) } +
      geom_line(linewidth = 0.7) + geom_point(size = 2.2) + coord_cartesian(ylim = yr) +
      facet_3x3() + labs(x = LAB$sf, y = ylab) + theme_thesis()
  }
  save_fig(p_desc, subdir, "descriptive_3x3", H_3X3)

  # 후속분석 그림
  if (fu$type == "three_way") {
    em <- emm_df(fit, c("sf", "int", "mean"))
    em <- add_letters(em, fu$pairs, c("int", "mean"))
    annot <- fu$sme %>% transmute(int, mean, label = f_label(F, p_adj))
    save_fig(plot_sme_lines(em, info, ylab, "3x3", annot = annot), subdir, "simple_main_effects_3x3", H_3X3)
    for (eff2 in c("sf:int", "sf:mean")) {
      line_var  <- setdiff(TERMS[[eff2]], "sf")
      facet_var <- setdiff(c("int", "mean"), line_var)
      em2 <- emm_df(fit, c("sf", "int", "mean"))
      si  <- fu$sint %>% filter(effect == eff2)
      annot2 <- data.frame(si$at, label = f_label(si$F, si$p_adj))   # 단순상호작용 F (그림 설명에 명시)
      names(annot2)[1] <- facet_var
      save_fig(plot_sint_lines(em2, info, ylab, line_var, facet_var, annot2), subdir,
               paste0("simple_interaction_sf_x_", line_var, "_by_", facet_var), H_1X3 + 1.5)
    }
  } else if (fu$type == "two_way") {
    for (tm in unique(fu$sme$effect)) {
      m  <- setdiff(TERMS[[tm]], "sf")
      em <- emm_df(fit, c("sf", m))
      pw <- fu$pairs %>% filter(effect == tm)
      pw[[m]] <- pw$at
      em <- add_letters(em, pw, m)
      sm <- fu$sme %>% filter(effect == tm)
      annot <- data.frame(sm$at, label = f_label(sm$F, sm$p_adj)); names(annot)[1] <- m
      save_fig(plot_sme_lines(em, info, ylab, "1x3", facet_var = m, annot = annot), subdir,
               paste0("simple_main_effects_by_", m), H_1X3)
    }
  } else if (fu$type == "main") {
    em <- emm_df(fit, "sf")
    em <- add_letters(em, fu$pairs, character(0))
    save_fig(plot_sme_lines(em, info, ylab, "none"), subdir, "posthoc_sf", 8, FIG_WIDTH_CM / 2)
  }

  # 요약 한 줄
  r3 <- eff[eff$term == "sf:int:mean", ]
  list(fit = fit, eff = eff, fu = fu,
       overview = eff %>% mutate(analysis = title, source = vapply(term, term_label, "")) %>%
         select(analysis, source, df1, df2, F, p, peta2),
       summary = sprintf("[%s] N = %d, 삼원상호작용 F(%d, %d) = %.2f, p %s, 편η² = %.4f\n    → %s",
                         title, fit$N, r3$df1, r3$df2, r3$F,
                         ifelse(r3$p < .001, "< .001", paste("=", fmt_p(r3$p))), r3$peta2, fu$note))
}

write_summary <- function(lines, name) {
  path <- file.path(OUT_DIR, paste0(name, ".txt"))
  writeLines(enc2utf8(lines), path, useBytes = TRUE)
  invisible(path)
}
