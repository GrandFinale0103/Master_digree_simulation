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
is_sig <- function(row) nrow(row) == 1 && row$p < ALPHA && (is.na(row$peta2) || row$peta2 >= MIN_PETA2)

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

# 후속분석 공통 절차 — 검정 방법만 바꿔 끼움 (분산분석 F / 로지스틱 우도비 χ²)
#   lev    : 요인 수준 목록
#   eff    : 효과 검정표 (term, p, peta2 — 로지스틱은 peta2 = NA)
#   tester : 대비 행렬 L → 검정 결과 data.frame (p 열 포함)
#   pairer : (int, mean) → 채점함수 간격 쌍별 비교 data.frame (level_a, level_b, p, p_adj)
#   forced : list(type, two) — 정해진 후속분석을 그대로 진행 (NULL = eff 의 유의성으로 판단)
#   contraster : 1행 대비 L → 추정값·검정 data.frame (단순상호작용 뒤 단순대비에 사용, NULL = 하지 않음)
followup_core <- function(lev, eff, tester, pairer, forced = NULL, contraster = NULL) {
  row <- function(tm) eff[eff$term == tm, ]
  res <- list(type = "none", two = character(0), sme = NULL, pairs = NULL, sint = NULL, note = "")
  if (is.null(forced)) {
    two <- c("sf:int", "sf:mean")[c(is_sig(row("sf:int")), is_sig(row("sf:mean")))]
    type <- if (is_sig(row("sf:int:mean"))) "three_way" else if (length(two)) "two_way"
            else if (is_sig(row("sf"))) "main" else "none"
    if (type != "two_way") two <- character(0)
  } else {
    type <- forced$type; two <- forced$two
  }
  res$type <- type; res$two <- two
  L_of <- function(sf, int, mean) build_L(list(lev = lev), sf, int, mean)

  if (type == "three_way") {
    cmb <- expand.grid(int = lev$int, mean = lev$mean, stringsAsFactors = FALSE)
    res$sme <- bind_rows(lapply(seq_len(nrow(cmb)), function(i)
      cbind(int = cmb$int[i], mean = cmb$mean[i], tester(L_of("C", cmb$int[i], cmb$mean[i])))))
    res$sme$p_adj <- p.adjust(res$sme$p, P_ADJUST)
    res$pairs <- bind_rows(lapply(seq_len(nrow(cmb)), function(i)
      cbind(int = cmb$int[i], mean = cmb$mean[i], pairer(cmb$int[i], cmb$mean[i]))))
    s1 <- bind_rows(lapply(lev$mean, function(m)
      cbind(effect = "sf:int", at_factor = "mean", at = m, tester(L_of("C", "C", m)))))
    s2 <- bind_rows(lapply(lev$int, function(i)
      cbind(effect = "sf:mean", at_factor = "int", at = i, tester(L_of("C", i, "C")))))
    s1$p_adj <- p.adjust(s1$p, P_ADJUST); s2$p_adj <- p.adjust(s2$p, P_ADJUST)
    res$sint <- bind_rows(s1, s2)
    res$note <- "삼원상호작용 유의 → 단순주효과(9개 조합) + 단순상호작용(문항 심각도별 채점함수×경계모수 간격, 경계모수 간격별 채점함수×문항 심각도)"
    # 단순대비: 단순상호작용 그림의 각 패널(문항 심각도 또는 경계모수 간격 고정)에서
    #   채점함수 간격 수준마다 선 변인(경계모수 간격 또는 문항 심각도) 수준끼리 쌍별 비교
    #   교정 묶음 = 같은 패널·같은 채점함수 간격 안의 3쌍
    if (!is.null(contraster)) {
      res$scontrast <- bind_rows(lapply(c("sf:int", "sf:mean"), function(eff2) {
        line <- setdiff(TERMS[[eff2]], "sf"); facet <- setdiff(c("int", "mean"), line)
        lvl <- lev[[line]]; cp <- combn(length(lvl), 2)
        bind_rows(lapply(lev[[facet]], function(fv) bind_rows(lapply(lev$sf, function(sv) {
          out <- bind_rows(lapply(seq_len(ncol(cp)), function(j) {
            v <- numeric(length(lvl)); v[cp[1, j]] <- 1; v[cp[2, j]] <- -1
            sp <- list(sf = sv, int = "avg", mean = "avg"); sp[[line]] <- v; sp[[facet]] <- fv
            cbind(effect = eff2, line_factor = line, facet_factor = facet, facet_at = fv, sf = sv,
                  level_a = lvl[cp[1, j]], level_b = lvl[cp[2, j]], contraster(L_of(sp$sf, sp$int, sp$mean)))
          }))
          out$p_adj <- p.adjust(out$p, P_ADJUST)
          out
        }))))
      }))
      res$note <- paste0(res$note, " + 단순대비(채점함수 간격 수준별 경계모수 간격·문항 심각도 쌍별 비교)")
    }
  } else if (type == "two_way") {
    res$sme <- bind_rows(lapply(two, function(tm) {
      m <- setdiff(TERMS[[tm]], "sf")
      out <- bind_rows(lapply(lev[[m]], function(l) {
        s <- list(int = "avg", mean = "avg"); s[[m]] <- l
        cbind(effect = tm, at_factor = m, at = l, tester(L_of("C", s$int, s$mean)))
      }))
      out$p_adj <- p.adjust(out$p, P_ADJUST)
      out
    }))
    res$pairs <- bind_rows(lapply(two, function(tm) {
      m <- setdiff(TERMS[[tm]], "sf")
      bind_rows(lapply(lev[[m]], function(l) {
        s <- list(int = "avg", mean = "avg"); s[[m]] <- l
        cbind(effect = tm, at_factor = m, at = l, pairer(s$int, s$mean))
      }))
    }))
    res$note <- sprintf("채점함수 포함 이원상호작용 유의 (%s) → 상대 변인 수준별 채점함수 간격의 단순주효과",
                        paste(vapply(two, term_label, ""), collapse = ", "))
  } else if (type == "main") {
    res$pairs <- pairer("avg", "avg")
    res$note  <- "채점함수 간격 주효과만 유의 → 사후검정(쌍별 비교)"
  } else {
    res$note <- "채점함수 간격의 주효과·상호작용 모두 유의하지 않음 → 후속분석 없음"
  }
  # 9개 조건별 채점함수 간격 단순주효과 + 쌍별 비교 (삼원상호작용이면 위에서 이미 계산)
  if (type == "three_way") {
    res$sme_cells <- res$sme; res$pairs_cells <- res$pairs
  } else if (!exists("ALWAYS_CELL_SME") || isTRUE(ALWAYS_CELL_SME)) {
    cmb <- expand.grid(int = lev$int, mean = lev$mean, stringsAsFactors = FALSE)
    res$sme_cells <- bind_rows(lapply(seq_len(nrow(cmb)), function(i)
      cbind(int = cmb$int[i], mean = cmb$mean[i], tester(L_of("C", cmb$int[i], cmb$mean[i])))))
    res$sme_cells$p_adj <- p.adjust(res$sme_cells$p, P_ADJUST)
    res$pairs_cells <- bind_rows(lapply(seq_len(nrow(cmb)), function(i)
      cbind(int = cmb$int[i], mean = cmb$mean[i], pairer(cmb$int[i], cmb$mean[i]))))
    res$note <- paste0(res$note, " / 9개 조건별 채점함수 간격 단순주효과·쌍별 비교 추가 진행")
  }
  if (!is.null(forced)) res$note <- paste0("[분산분석과 같은 후속분석] ", res$note)
  res
}

followup_between <- function(fit, eff, forced = NULL) {
  followup_core(fit$lev, eff, function(L) test_L(fit, L),
                function(int, mean) pairwise_sf(fit, int, mean), forced,
                contraster = function(L) est_L(fit, L))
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

# 모형이 들어간 효과 이름 → 그 효과에 들어간 개체간 변인
model_factors <- function(tm) if (tm == "model") character(0) else TERMS[[sub("^model:", "", tm)]]
# 유의한 효과 중 더 높은 차수의 유의한 효과에 포함되지 않는 최고차 효과
highest_model_terms <- function(sig_terms) {
  Filter(function(tm) !any(vapply(setdiff(sig_terms, tm), function(o)
    all(model_factors(tm) %in% model_factors(o)) && length(model_factors(o)) > length(model_factors(tm)),
    logical(1))), sig_terms)
}

# 모형이 들어간 유의한 효과 중 최고차 효과마다: 그 효과의 다른 변인 수준 조합별로 모형 차이(NRM − GPCM) 검정
followup_mixed <- function(mx) {
  tab <- mx$table %>% filter(part == "개체내", !grepl("^error", term))
  sig_terms <- tab$term[tab$p < ALPHA & tab$peta2 >= MIN_PETA2]
  highest <- highest_model_terms(sig_terms)
  if (!length(highest)) return(list(highest = character(0), sme = NULL))
  sme <- bind_rows(lapply(highest, function(tm) {
    fs  <- model_factors(tm)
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
                               fileEncoding = "UTF-8", qmethod = "double", na = ""))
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
plot_sme_lines <- function(em, info, ylab, panel = c("3x3", "1x3", "none"), facet_var = NULL, annot = NULL,
                           yax = NULL) {
  panel <- match.arg(panel)
  em <- em %>% mutate(y = info$tr(est), ylo = info$tr(lo), yhi = info$tr(hi)) %>% to_factor_cols()
  yr <- if (is.null(yax)) pad_range(c(em$ylo, em$yhi), include0 = info$zero, top = 0.3) else yax$lim
  if (panel == "3x3" && identical(info$lab, LAB$trans)) {
    # 전치 비율 9개 조건 단순주효과: 기술 그림을 대신하므로 막대(기술 그림과 같은 모양), y축 눈금 항상 0~100
    #   100 위 여백(눈금 없음)은 패널 왼쪽 위 F·χ² 표기와 문자 a·b·c 자리
    p <- ggplot(em, aes(x = f_sf, y = y)) +
      geom_col(width = 0.6, fill = "grey65", colour = "black", linewidth = 0.3) +
      geom_errorbar(aes(ymin = ylo, ymax = yhi), width = 0.15, linewidth = 0.5) +
      geom_text(aes(y = yhi, label = letter), vjust = -0.5, size = (FONT_PT - 1) / PT, family = FONT_FAMILY) +
      scale_y_continuous(breaks = seq(0, 100, 25)) +
      coord_cartesian(ylim = c(0, 118), expand = FALSE) +
      labs(x = LAB$sf, y = ylab) + theme_thesis() + facet_3x3()
  } else {
  p <- ggplot(em, aes(x = f_sf, y = y, group = 1)) +
    { if (info$zero) geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.4) } +
    geom_errorbar(aes(ymin = ylo, ymax = yhi), width = 0.15, linewidth = 0.5) +
    geom_line(linewidth = 0.7) + geom_point(size = 2.2) +
    geom_text(aes(y = yhi, label = letter), vjust = -0.5, size = (FONT_PT - 1) / PT, family = FONT_FAMILY) +
    coord_cartesian(ylim = yr) +
    labs(x = LAB$sf, y = ylab) + theme_thesis() + pct_breaks(info) + y_scale(yax)
  if (panel == "3x3") p <- p + facet_3x3()
  }
  if (panel == "1x3") p <- p + facet_grid(cols = vars(.data[[FACTOR_COL[[facet_var]]]]),
                                          labeller = labeller(.cols = function(x) paste0(FACTOR_LAB[[facet_var]], " = ", x)))
  if (!is.null(annot)) {
    annot <- to_factor_cols(annot)
    p <- p + geom_text(data = annot, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
                       hjust = -0.08, vjust = 1.4, size = (FONT_PT - 1) / PT, family = FONT_FAMILY,
                       parse = any(grepl("^chi\\^2", annot$label)))
  }
  p
}

# 여러 선 (단순상호작용: 조절변인 수준마다 선 하나)
plot_sint_lines <- function(em, info, ylab, line_var, facet_var, annot = NULL, yax = NULL) {
  em <- em %>% mutate(y = info$tr(est), ylo = info$tr(lo), yhi = info$tr(hi)) %>% to_factor_cols()
  lv <- levels(em[[FACTOR_COL[[line_var]]]])
  em$series <- factor(em[[line_var]], levels = lv)
  yr <- if (is.null(yax)) pad_range(c(em$ylo, em$yhi), include0 = info$zero, top = 0.25) else yax$lim
  pd <- position_dodge(width = 0.25)
  p <- ggplot(em, aes(x = f_sf, y = y, group = series, colour = series, linetype = series, shape = series)) +
    { if (info$zero) geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.4) } +
    geom_errorbar(aes(ymin = ylo, ymax = yhi), width = 0.2, linewidth = 0.45, linetype = "solid", position = pd) +
    geom_line(linewidth = 0.75, position = pd) + geom_point(size = 2.3, position = pd) +
    series_scales(lv, FACTOR_LAB[[line_var]]) +
    facet_grid(cols = vars(.data[[FACTOR_COL[[facet_var]]]]),
               labeller = labeller(.cols = function(x) paste0(FACTOR_LAB[[facet_var]], " = ", x))) +
    coord_cartesian(ylim = yr) + labs(x = LAB$sf, y = ylab) + theme_thesis() + pct_breaks(info) + y_scale(yax)
  if (!is.null(annot)) {
    annot <- to_factor_cols(annot)
    p <- p + geom_text(data = annot, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
                       hjust = -0.08, vjust = 1.4, size = (FONT_PT - 1) / PT, family = FONT_FAMILY,
                       parse = any(grepl("^chi\\^2", annot$label)))
  }
  p
}

# 단순대비 그림 (3×3): x = 대비하는 변인(경계모수 간격 또는 문항 심각도), 행 = 채점함수 간격,
#   열 = 단순상호작용 패널 변인 (열 제목에 그 열의 단순상호작용 F 또는 χ², 유의 표시는 작은 위첨자)
#   패널 하나 = 대비 묶음 하나 → 점 위 문자(a, b, c)는 그 패널 안의 세 점끼리만 비교
#   em: sf, int, mean, est, lo, hi / sc: 단순대비 / sint: 단순상호작용 (F 또는 chisq, p_adj)
plot_scontrast <- function(em, sc, sint, eff2, info, ylab, yax = NULL) {
  line  <- setdiff(TERMS[[eff2]], "sf"); facet <- setdiff(c("int", "mean"), line)
  lv_of <- list(sf = SF_LEVELS, int = INT_LEVELS, mean = MEAN_LEVELS)
  em <- em %>% left_join(sint_letters(em, sc, eff2), by = c("sf", "int", "mean")) %>%
    mutate(y = info$tr(est), ylo = info$tr(lo), yhi = info$tr(hi))
  em$xv <- factor(em[[line]], levels = lv_of[[line]])
  si <- sint %>% filter(effect == eff2)
  stat_txt <- if ("F" %in% names(si)) sprintf('"(F = %s"', formatC(si$F, format = "f", digits = 2, big.mark = ","))
              else sprintf('"(" * chi^2 * " = %s"', formatC(si$chisq, format = "f", digits = 2, big.mark = ","))
  mark <- ifelse(si$p_adj < ALPHA, sig_mark(si$p_adj), "n.s.")
  col_lab <- setNames(sprintf('atop("%s = %s", %s^"%s" * ")")', FACTOR_LAB[[facet]], si$at, stat_txt, mark), si$at)
  em$col_lab <- factor(col_lab[em[[facet]]], levels = col_lab[lv_of[[facet]][lv_of[[facet]] %in% names(col_lab)]])
  row_lab <- setNames(sprintf('"%s = %s"', LAB$sf, SF_LEVELS), SF_LEVELS)
  em$row_lab <- factor(row_lab[em$sf], levels = row_lab)
  yr <- if (is.null(yax)) pad_range(c(em$ylo, em$yhi), include0 = info$zero, top = 0.22) else yax$lim
  ggplot(em, aes(x = xv, y = y, group = 1)) +
    { if (info$zero) geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.4) } +
    geom_errorbar(aes(ymin = ylo, ymax = yhi), width = 0.15, linewidth = 0.5) +
    geom_line(linewidth = 0.7) + geom_point(size = 2.3) +
    geom_text(aes(y = yhi, label = letter), vjust = -0.45, size = FONT_PT / PT, family = FONT_FAMILY,
              fontface = "bold") +
    facet_grid(rows = vars(row_lab), cols = vars(col_lab), labeller = label_parsed) +
    coord_cartesian(ylim = yr) + labs(x = FACTOR_LAB[[line]], y = ylab) + theme_thesis() + pct_breaks(info) +
    y_scale(yax)
}

# 단순대비 결과 → 패널·채점함수 간격마다 선 변인 수준의 문자 (같은 문자 = 교정 후 차이 없음)
sint_letters <- function(em, sc, eff2) {
  line <- setdiff(TERMS[[eff2]], "sf"); facet <- setdiff(c("int", "mean"), line)
  em$letter <- ""
  for (fv in unique(em[[facet]])) for (sv in unique(em$sf)) {
    sel <- em[[facet]] == fv & em$sf == sv
    pw  <- sc[sc$effect == eff2 & sc$facet_at == fv & sc$sf == sv, ]
    em$letter[sel] <- cld_letters(em[[line]][sel], em$est[sel], pw)
  }
  em %>% select(sf, int, mean, letter)
}

# 단순대비 표
fmt_scontrast <- function(sc, scale = 1, logit = FALSE, sint = NULL) {
  if (is.null(sc) || !nrow(sc)) return(NULL)
  cond <- sprintf("%s = %s, %s = %s", FACTOR_LAB[sc$facet_factor], sc$facet_at, LAB$sf, sc$sf)
  comp <- sprintf("%s %s vs %s", FACTOR_LAB[sc$line_factor], sc$level_a, sc$level_b)
  si_mark <- if (!is.null(sint)) {
    key <- paste(sint$effect, sint$at)
    sig_mark(sint$p_adj[match(paste(sc$effect, sc$facet_at), key)])
  } else ""
  base <- data.frame(`단순상호작용` = vapply(sc$effect, term_label, ""), `조건` = cond, `비교` = comp,
                     `단순상호작용 유의(교정)` = si_mark, check.names = FALSE)
  if (logit) {
    cbind(base, data.frame(`승산비(OR)` = signif(sc$OR, 4), `OR 95% 하한` = signif(sc$OR_lo, 4),
                           `OR 95% 상한` = signif(sc$OR_hi, 4), `LR χ²` = round(sc$chisq, 2), df = sc$df,
                           p = fmt_p(sc$p), `교정 p` = fmt_p(sc$p_adj), `유의(교정)` = sig_mark(sc$p_adj), check.names = FALSE))
  } else {
    cbind(base, data.frame(`평균 차이(분석 척도)` = round(sc$est * scale, 4), SE = round(sc$se * scale, 4),
                           t = round(sc$t, 2), df = sc$df, p = fmt_p(sc$p), `교정 p` = fmt_p(sc$p_adj),
                           `유의(교정)` = sig_mark(sc$p_adj), check.names = FALSE))
  }
}

# 전치 비율(%) 그림은 위 여백을 늘려도 눈금은 0~100 안에서만 표시
pct_breaks <- function(info) {
  if (!identical(info$lab, LAB$trans)) return(NULL)
  scale_y_continuous(breaks = function(l) { b <- scales::extended_breaks()(l); b[b >= 0 & b <= 100] })
}

f_label <- function(F, p_adj) sprintf("F = %s%s", formatC(F, format = "f", digits = 2, big.mark = ","),
                                      ifelse(p_adj < ALPHA, sig_mark(p_adj), " (n.s.)"))

# ── Bias·RMSE y축 묶음 ─────────────────────────────────────────────────────
#   묶음 A: GPCM, NRM(극단값 제외) / 묶음 B: NRM(전체), NRM(채점함수 전치 제외)
#   00_config.R 의 Y_LIMITS 가 NULL 이면 묶음의 모든 그림 값으로 공통 범위를 정함
y_scale <- function(yax) if (is.null(yax)) NULL else scale_y_continuous(breaks = yax$breaks)

# NRM 반복 집합 (04번과 같은 정의)
nrm_flags <- function(nrm) {
  dak <- cbind(nrm$ak1 - nrm$ak0, nrm$ak2 - nrm$ak1, nrm$ak3 - nrm$ak2, nrm$ak4 - nrm$ak3)
  nrm$sf_rev <- apply(dak[, SF_REV_POSITIONS, drop = FALSE] <= 0, 1, any)
  nrm$extreme_rep <- apply(abs(as.matrix(nrm[, paste0("err_b", 1:4)])) >= EXTREME_CUT, 1, any)
  nrm
}
nrm_set_reps <- function(nrm, set, param) {
  switch(set,
         all = nrm,
         excl_extreme = if (EXTREME_UNIT == "rep") nrm[!nrm$extreme_rep, ]
                        else nrm[abs(nrm[[paste0("err_", param)]]) < EXTREME_CUT, ],
         excl_sfrev = nrm[!nrm$sf_rev, ])
}
Y_GROUP_SETS <- list(A = c("gpcm", "excl_extreme"), B = c("all", "excl_sfrev"))

# 반복 집합 하나(gpcm / all / excl_extreme / excl_sfrev)의 모든 그림 값
#   PARAMS 마다 조건별 Bias·RMSE + 조건별 95% 신뢰구간 끝 (오차막대도 잘리지 않게)
.y_values_cache <- new.env()
set_values <- function(set, measure) {
  key <- paste(set, measure, EXTREME_CUT, EXTREME_UNIT)
  if (!is.null(.y_values_cache[[key]])) return(.y_values_cache[[key]])
  if (set == "gpcm") r0 <- prepare_reps(readRDS(file.path(DATA_DIR, "gpcm_item1.rds")))
  else {
    nf <- file.path(DATA_DIR, "nrm_item1.rds")
    if (!file.exists(nf)) return(NULL)
    r0 <- nrm_flags(prepare_reps(readRDS(nf)))
  }
  info <- measure_info(measure)
  v <- unlist(lapply(PARAMS, function(pm) {
    r <- if (set == "gpcm") r0 else nrm_set_reps(r0, set, pm)
    if (!nrow(r)) return(NULL)
    ci <- tryCatch({ em <- emm_df(anova_fit(r, measure_dv(measure, pm)), c("sf", "int", "mean"))
                     info$tr(c(em$lo, em$hi)) }, error = function(e) NULL)
    c(describe_cells(r, measure, pm)$value, ci)
  }))
  .y_values_cache[[key]] <- v
  v
}
group_values <- function(group, measure) unlist(lapply(Y_GROUP_SETS[[group]], set_values, measure = measure))

# 값 전체(+0)를 담는 범위: 위로 12% 여유(패널 왼쪽 위 F·χ² 표기 자리), 보기 좋은 눈금 간격으로 반올림
auto_axis <- function(v, measure) {
  v <- c(v[is.finite(v)], 0)
  w <- diff(range(v)); if (w == 0) w <- 1
  lo <- min(v) - ifelse(min(v) < 0, 0.05 * w, 0); hi <- max(v) + 0.12 * w
  step <- diff(pretty(c(lo, hi), n = 7))[1]
  lim <- c(floor(lo / step) * step, ceiling(hi / step) * step)
  if (measure == "rmse") lim[1] <- 0
  list(lim = lim, breaks = seq(lim[1], lim[2], by = step))
}
y_fits <- function(lim, v) { v <- v[is.finite(v)]; !length(v) || all(v >= lim[1] - 1e-9 & v <= lim[2] + 1e-9) }

# y축 범위와 눈금: list(lim, breaks, fixed)
#   values = 그 그림(분석)의 조건별 값 — Bias 범위를 "direction" 으로 정할 때 사용
bias_direction <- function(v) {
  v <- v[is.finite(v)]
  dl <- BIAS_DIR_LIMITS
  dir <- if (max(c(v, 0)) > -min(c(v, 0))) "over" else "under"
  if (any(v < dl[[dir]][1] | v > dl[[dir]][2])) dir <- "sym"
  dir
}
DIR_LAB <- c(over = "과대추정 경향", under = "과소추정 경향", sym = "대칭", override = "개별 지정(Y_OVERRIDE, 여백 포함)",
             fallback = "자동(고정 범위에 다 담기지 않아 이 분석 값으로 정함)")
#   check = 그 분석의 조건별 값 + 95% 신뢰구간 끝 — 고정 범위(Y_LIMITS·Y_OVERRIDE·방향 범위)에 다 담기지 않으면
#           그 분석만 자동 범위로 바꿈 (예: EXTREME_CUT = 100 에서 NRM(극단값 제외) b4 RMSE 만 0~3 을 넘으면
#           b4 그림만 자동, b1~b3 은 0~3 그대로)
#   set   = 쓰지 않음 (예전 호출과 맞추려고 남겨 둠)
y_axis <- function(measure, group, values = NULL, key = NULL, set = NULL, check = values) {
  if (is.null(group) || !measure %in% c("bias", "rmse") || !exists("Y_LIMITS")) return(NULL)
  fallback <- function() {
    a <- auto_axis(check, measure)
    list(lim = a$lim, breaks = a$breaks, fixed = FALSE, group = group, dir = "fallback")
  }
  set_ok <- function(lim) y_fits(lim, check)
  if (!is.null(key) && exists("Y_OVERRIDE") && !is.null(Y_OVERRIDE[[key]])) {   # 분석별 지정
    o <- Y_OVERRIDE[[key]]
    pad <- if (is.null(o$pad)) 0 else o$pad
    step <- if (is.null(o$step)) diff(pretty(o$lim, n = 5))[1] else o$step
    lim_o <- o$lim + c(-1, 1) * pad * diff(o$lim)
    if (y_fits(lim_o, check))
      return(list(lim = lim_o, breaks = seq(o$lim[1], o$lim[2], by = step),
                  fixed = TRUE, group = group, dir = "override"))
    message(sprintf("  [y축] %s: Y_OVERRIDE 범위에 값이 다 담기지 않아 무시", key))
  }
  lim  <- Y_LIMITS[[group]][[measure]]
  step <- if (exists("Y_BREAK_STEP")) Y_BREAK_STEP[[group]][[measure]] else NULL
  dir  <- NA_character_
  if (is.character(lim) && lim == "direction") {
    dir <- bias_direction(if (is.null(values)) group_values(group, measure) else values)
    lim <- BIAS_DIR_LIMITS[[dir]]
    if (!y_fits(lim, check)) { dir <- "sym"; lim <- BIAS_DIR_LIMITS[["sym"]] }
    if (!y_fits(lim, check)) return(fallback())
  } else if (!is.null(lim) && !set_ok(lim)) return(fallback())
  fixed <- !is.null(lim)
  if (!fixed) {                                   # 자동: 묶음 값·신뢰구간 전체 + 0
    a <- auto_axis(group_values(group, measure), measure)
    lim <- a$lim
    if (is.null(step)) step <- diff(a$breaks[1:2])
  }
  if (is.null(step)) step <- diff(pretty(lim, n = 5))[1]
  list(lim = lim, breaks = seq(lim[1], lim[2], by = step), fixed = fixed, group = group, dir = dir)
}

# 그림 값이 y축 범위 밖으로 나가는지 기록 (조건별 값, 신뢰구간 끝)
y_check <- function(title, measure, yax, values, ci = NULL) {
  if (is.null(yax)) return(NULL)
  if (is.null(ci) || !any(is.finite(ci))) ci <- c(NA_real_, NA_real_)
  data.frame(analysis = title, group = yax$group, measure = measure,
             lim_low = yax$lim[1], lim_high = yax$lim[2], fixed = yax$fixed,
             dir = if (is.null(yax$dir)) NA_character_ else yax$dir,
             value_min = min(values, na.rm = TRUE), value_max = max(values, na.rm = TRUE),
             n_value_out = sum(values < yax$lim[1] | values > yax$lim[2], na.rm = TRUE),
             ci_min = suppressWarnings(min(ci, na.rm = TRUE)), ci_max = suppressWarnings(max(ci, na.rm = TRUE)),
             n_ci_out = sum(ci < yax$lim[1] | ci > yax$lim[2], na.rm = TRUE))
}
write_y_report <- function(yr, name) {
  if (is.null(yr) || !nrow(yr)) return(invisible(NULL))
  lines <- c("Bias·RMSE 그림의 y축 범위와 실제 값 (조건별 값 / 9개 조건 단순주효과 그림의 95% 신뢰구간 끝)",
             "묶음 A = GPCM, NRM(극단값 제외) / 묶음 B = NRM(전체), NRM(채점함수 전치 제외)", "",
             paste0(sprintf("%-40s 묶음 %s  범위 [%g, %g]%s | 값 %.3f ~ %.3f (범위 밖 %d)",
                     yr$analysis, yr$group, yr$lim_low, yr$lim_high,
                     ifelse(!is.na(yr$dir), paste0(" ", DIR_LAB[yr$dir]), ifelse(yr$fixed, " 고정", " 자동")),
                     yr$value_min, yr$value_max, yr$n_value_out),
                    ifelse(is.finite(yr$ci_min), sprintf(" | CI %.3f ~ %.3f (범위 밖 %d)", yr$ci_min, yr$ci_max, yr$n_ci_out), "")),
             "", "범위 밖 값은 그림에서 패널 밖으로 잘림 → 00_config.R 의 Y_LIMITS 를 넓히거나 NULL(자동)로 바꿈")
  out <- yr %>% filter(n_value_out > 0 | n_ci_out > 0)
  if (nrow(out)) message(sprintf("  [주의] y축 범위 밖 값이 있는 그림 %d개 → %s", nrow(out),
                                 file.path(OUT_DIR, paste0(name, ".txt"))))
  write_summary(lines, name)
}

# 3원 분산분석 결과 전체(표·그림·요약) — 한 종속변인
#   reps: 반복 자료, measure: "trans"/"bias"/"rmse", param: 경계모수, subdir: 저장 폴더 이름, title: 요약용 이름
#   ygroup: Bias·RMSE y축 묶음 ("A" / "B", NULL = 그림마다 자동)
run_between_analysis <- function(reps, measure, param, subdir, title, ygroup = NULL, yset = NULL) {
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
  if (!is.null(fu$scontrast))
    save_table(fmt_scontrast(fu$scontrast, if (is.na(info$scale)) 1 else scl, sint = fu$sint), subdir, "simple_contrasts")
  if (!is.null(fu$pairs)) save_table(fmt_pairs(fu$pairs, if (is.na(info$scale)) 1 else scl), subdir, "pairwise")
  if (fu$type != "three_way" && !is.null(fu$sme_cells)) {   # 9개 조건 단순주효과 (삼원이면 위 파일과 같음)
    save_table(fmt_sme(fu$sme_cells), subdir, "simple_main_effects_9cells")
    save_table(fmt_pairs(fu$pairs_cells, if (is.na(info$scale)) 1 else scl), subdir, "pairwise_9cells")
  }

  # 기술 그림 (3×3)
  em_all <- emm_df(fit, c("sf", "int", "mean"))
  yax <- y_axis(measure, ygroup, desc$value, key = subdir, set = yset,
                check = c(desc$value, info$tr(c(em_all$lo, em_all$hi))))
  dplot <- desc %>% mutate(y = value)
  yr <- if (is.null(yax)) pad_range(dplot$y, include0 = info$zero) else yax$lim
  p_desc <- if (measure == "trans") {
    plot_trans_bars(dplot, ylab)
  } else {
    ggplot(dplot, aes(x = f_sf, y = y, group = 1)) +
      { if (info$zero) geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.4) } +
      geom_line(linewidth = 0.7) + geom_point(size = 2.2) + coord_cartesian(ylim = yr) +
      facet_3x3() + labs(x = LAB$sf, y = ylab) + theme_thesis() + y_scale(yax)
  }
  save_fig(p_desc, subdir, "descriptive_3x3", H_3X3)
  ycheck <- y_check(title, measure, yax, desc$value, info$tr(c(em_all$lo, em_all$hi)))

  # 후속분석 그림
  #   9개 조건별 단순주효과 (삼원상호작용 유의 또는 ALWAYS_CELL_SME): 조건별 추정값 ±95% CI, F, 문자(a, b, c)
  if (!is.null(fu$sme_cells)) {
    em <- emm_df(fit, c("sf", "int", "mean"))
    em <- add_letters(em, fu$pairs_cells, c("int", "mean"))
    annot <- fu$sme_cells %>% transmute(int, mean, label = f_label(F, p_adj))
    save_fig(plot_sme_lines(em, info, ylab, "3x3", annot = annot, yax = yax), subdir, "simple_main_effects_3x3", H_3X3)
  }
  if (fu$type == "three_way") {
    for (eff2 in c("sf:int", "sf:mean")) {
      line_var  <- setdiff(TERMS[[eff2]], "sf")
      facet_var <- setdiff(c("int", "mean"), line_var)
      em2 <- emm_df(fit, c("sf", "int", "mean"))
      si  <- fu$sint %>% filter(effect == eff2)
      annot2 <- data.frame(si$at, label = f_label(si$F, si$p_adj))   # 단순상호작용 F (그림 설명에 명시)
      names(annot2)[1] <- facet_var
      save_fig(plot_sint_lines(em2, info, ylab, line_var, facet_var, annot2, yax = yax), subdir,
               paste0("simple_interaction_sf_x_", line_var, "_by_", facet_var), H_1X3 + 1.5)
      if (!is.null(fu$scontrast))   # 단순대비 그림 (x = 대비 변인, 행 = 채점함수 간격, 열 = 패널 변인)
        save_fig(plot_scontrast(em2, fu$scontrast, fu$sint, eff2, info, ylab, yax = yax), subdir,
                 paste0("simple_contrasts_", line_var, "_by_", facet_var), H_3X3 + 1)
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
      save_fig(plot_sme_lines(em, info, ylab, "1x3", facet_var = m, annot = annot, yax = yax), subdir,
               paste0("simple_main_effects_by_", m), H_1X3)
    }
  } else if (fu$type == "main") {
    em <- emm_df(fit, "sf")
    em <- add_letters(em, fu$pairs, character(0))
    save_fig(plot_sme_lines(em, info, ylab, "none", yax = yax), subdir, "posthoc_sf", 8, FIG_WIDTH_CM / 2)
  }

  # 요약 한 줄
  r3 <- eff[eff$term == "sf:int:mean", ]
  list(fit = fit, eff = eff, fu = fu, ycheck = ycheck,
       overview = eff %>% mutate(analysis = title, source = vapply(term, term_label, "")) %>%
         select(analysis, source, df1, df2, F, p, peta2),
       summary = sprintf("[%s] N = %d, 삼원상호작용 F(%d, %d) = %.2f, p %s, 편η² = %.4f\n    → %s",
                         title, fit$N, r3$df1, r3$df2, r3$F,
                         ifelse(r3$p < .001, "< .001", paste("=", fmt_p(r3$p))), r3$peta2, fu$note))
}

# ── NRM − GPCM 차이 막대 (0 기준: 위 = NRM 이 더 높음, 아래 = GPCM 이 더 높음) ──────────
#   흑백 구분: 위 막대 = 짙은 회색, 아래 막대 = 흰색 (모두 검은 테두리)
DIFF_LAB  <- c(pos = "NRM 전치 비율이 더 높음", neg = "GPCM 전치 비율이 더 높음")
DIFF_FILL <- setNames(c("grey30", "white"), DIFF_LAB)
DIFF_AXIS <- "전치 비율 차이(NRM \u2212 GPCM)"
diff_side <- function(v) factor(ifelse(v >= 0, DIFF_LAB[["pos"]], DIFF_LAB[["neg"]]), levels = DIFF_LAB)
diff_scale_y <- function(v) {
  lim <- max(5, max(abs(v), na.rm = TRUE)) * 1.3
  scale_y_continuous(limits = c(-lim, lim), labels = function(b) paste0(b, "%p"))
}
diff_layers <- function() list(
  geom_hline(yintercept = 0, colour = "black", linewidth = 0.4),
  geom_col(width = 0.6, colour = "black", linewidth = 0.3),
  scale_fill_manual(values = DIFF_FILL, name = NULL, drop = FALSE),
  theme_thesis())

# 조건별 기술 차이 (3×3): d = f_sf, f_int, f_mean, diff(%p)
plot_diff_bars <- function(d) {
  d$side <- diff_side(d$diff)
  ggplot(d, aes(x = f_sf, y = diff, fill = side)) + diff_layers() + diff_scale_y(d$diff) +
    facet_3x3() + labs(x = LAB$sf, y = DIFF_AXIS)
}

# 모형 차이(NRM − GPCM) 단순주효과 그림 — 최고차 효과마다 한 장
#   sme: effect, sf, int, mean, gpcm, nrm (비율), p_adj  /  막대 = 차이(%p), 표시 = 교정 후 유의
plot_model_effects <- function(sme, highest, subdir) {
  for (tm in highest) {
    fs <- model_factors(tm)
    d  <- sme %>% filter(effect == tm) %>%
      mutate(diff = 100 * (nrm - gpcm), side = diff_side(diff), label = sig_mark(p_adj),
             vj = ifelse(diff >= 0, -0.4, 1.4))
    if (!length(fs)) {
      d$x <- factor(LAB$model)
      p2 <- ggplot(d, aes(x = x, y = diff, fill = side)) + diff_layers() + diff_scale_y(d$diff) +
        geom_text(aes(label = label, vjust = vj), size = (FONT_PT - 1) / PT, family = FONT_FAMILY) +
        labs(x = NULL, y = DIFF_AXIS)
      save_fig(p2, subdir, "simple_effects_model", 9, FIG_WIDTH_CM / 2)
      next
    }
    xv <- if ("sf" %in% fs) "sf" else fs[1]
    others <- setdiff(fs, xv)
    lv_of <- list(sf = SF_LEVELS, int = INT_LEVELS, mean = MEAN_LEVELS)
    d[[xv]] <- factor(d[[xv]], levels = lv_of[[xv]])
    for (f in others) d[[FACTOR_COL[[f]]]] <- factor(d[[f]], levels = lv_of[[f]])
    p2 <- ggplot(d, aes(x = .data[[xv]], y = diff, fill = side)) + diff_layers() + diff_scale_y(d$diff) +
      geom_text(aes(label = label, vjust = vj), size = (FONT_PT - 1) / PT, family = FONT_FAMILY) +
      labs(x = FACTOR_LAB[[xv]], y = DIFF_AXIS)
    h <- 9
    if (length(others) == 1) {
      f <- others
      p2 <- p2 + facet_grid(cols = vars(.data[[FACTOR_COL[[f]]]]),
                            labeller = labeller(.cols = function(x) paste0(FACTOR_LAB[[f]], " = ", x)))
      h <- H_1X3 + 0.5
    } else if (length(others) == 2) {
      p2 <- p2 + facet_3x3(); h <- H_3X3
    }
    w <- if (length(others)) FIG_WIDTH_CM else FIG_WIDTH_CM * 0.6
    save_fig(p2, subdir, paste0("simple_effects_", gsub(":", "_x_", tm)), h, w)
  }
}

# NRM 조건별 전치 비율 (막대) 중 채점함수 전치 동반 몫 (짙은 회색) — 막대 위 숫자 = 전치 중 채점함수 전치 비중(%)
#   d: f_sf, f_int, f_mean, nrm, nrm_sfrev, nrm_nosfrev (%), share_sfrev (%)
SFREV_LAB <- c(no = "채점함수 전치 없음", yes = "채점함수 전치 동반")
plot_nrm_sfrev <- function(d) {
  long <- bind_rows(d %>% transmute(f_sf, f_int, f_mean, part = SFREV_LAB[["no"]], value = nrm_nosfrev),
                    d %>% transmute(f_sf, f_int, f_mean, part = SFREV_LAB[["yes"]], value = nrm_sfrev)) %>%
    mutate(part = factor(part, levels = SFREV_LAB))
  lab <- d %>% mutate(label = ifelse(is.na(share_sfrev), "", sprintf("%.0f%%", share_sfrev)))
  ggplot(long, aes(x = f_sf, y = value, fill = part)) +
    geom_col(width = 0.6, colour = "black", linewidth = 0.3, position = position_stack(reverse = TRUE)) +
    geom_text(data = lab, aes(x = f_sf, y = nrm, label = label), inherit.aes = FALSE, vjust = -0.4,
              size = (FONT_PT - 2) / PT, family = FONT_FAMILY) +
    scale_fill_manual(values = setNames(c("grey80", "grey20"), SFREV_LAB), name = NULL) +
    scale_y_continuous(limits = c(0, max(100, max(d$nrm) * 1.12)), expand = expansion(mult = c(0, 0.03))) +
    facet_3x3() + labs(x = LAB$sf, y = paste0("NRM ", LAB$trans)) + theme_thesis()
}

# 조건별 전치 비율 막대 (3×3 기술 그림, y축 0~100%) — GPCM 분산분석·모든 로지스틱 분석 공통
plot_trans_bars <- function(d, ylab) {   # d: f_sf, f_int, f_mean, value (%)
  ggplot(d, aes(x = f_sf, y = value)) +
    geom_col(width = 0.6, fill = "grey65", colour = "black", linewidth = 0.3) +
    scale_y_continuous(limits = c(0, max(100, d$value)), expand = expansion(mult = c(0, 0.03))) +
    facet_3x3() + labs(x = LAB$sf, y = ylab) + theme_thesis()
}

write_summary <- function(lines, name) {
  path <- file.path(OUT_DIR, paste0(name, ".txt"))
  writeLines(enc2utf8(lines), path, useBytes = TRUE)
  invisible(path)
}

# =============================================================================
# 8. 로지스틱 회귀 (전치 여부 — 분산분석과 같은 가설·같은 후속분석)
#
# 3원 개체간 (GPCM): 포화 로지스틱 모형 (셀 로짓 θ_c = logit p_c)
#   효과 검정 = 대비 Lθ = 0 의 우도비 검정: LR χ² = 2[ℓ(포화) − ℓ(Lθ = 0 제약 하 최대우도)], df = L 의 행 수
#   → 가중하지 않은 로짓 주변평균에 대한 Type III 우도비 검정 (car::Anova(glm, type = 3, test = "LR"),
#     합-0 대비와 같음). 제약 하 최대우도는 뉴턴-랩슨으로 직접 계산 (전치가 0%·100% 에 가까운 셀이 있어도 수렴)
#   단순주효과·단순상호작용·쌍별 비교도 같은 L 로 우도비 검정
#   효과크기: 승산비(OR, 쌍별 비교), 의사 R² = LR χ² / 영모형 이탈도
#
# 4원 혼합 (GPCM vs NRM): 같은 반복을 두 모형으로 추정한 짝 자료 → 반복을 군집으로 둔
#   GEE 로지스틱 (포화 평균 구조, 로버스트 공분산) 의 Wald χ² 검정
#   셀마다 두 모형의 로짓과 공분산: Var(θ̂) = 1/(n p(1−p)),
#                                   Cov(θ̂_G, θ̂_N) = (p_GN − p_G p_N) / (n p_G(1−p_G) p_N(1−p_N))
#   (p_GN = 두 모형 모두 전치된 비율) — geepack::geeglm 의 로버스트 공분산과 같음
#   개체간 효과 = 두 모형 로짓 평균, 모형이 들어간 효과 = 로짓 차이 (NRM − GPCM, = log 승산비)
#
# 셀 보정 (00_config.R 의 LOGIT_CC, 기본 0.5): 모든 셀에서 전치 수 x → x + 0.5, 반복 수 n → n + 1
#   (Haldane–Anscombe 보정). 전치 0% 셀의 로짓이 무한대가 되어 검정이 계산되지 않는 분리 문제를 막음
#   우도비 검정·Wald 검정·승산비·신뢰구간 모두 보정한 값으로 계산. LOGIT_CC = 0 이면 보정하지 않음
#   (0 일 때도 0%·100% 셀만은 승산비·Wald 계산을 위해 같은 방식으로 보정)
# =============================================================================
logit_cells <- function(df, y = "transposed") {
  d <- data.frame(f_sf = df$f_sf, f_int = df$f_int, f_mean = df$f_mean, y = df[[y]])
  lev  <- list(sf = levels(d$f_sf), int = levels(d$f_int), mean = levels(d$f_mean))
  grid <- expand.grid(f_sf = lev$sf, f_int = lev$int, f_mean = lev$mean, stringsAsFactors = FALSE)
  key  <- factor(paste(d$f_sf, d$f_int, d$f_mean, sep = "|"),
                 levels = paste(grid$f_sf, grid$f_int, grid$f_mean, sep = "|"))
  n <- as.numeric(table(key)); x <- as.numeric(tapply(d$y, key, sum)); x[is.na(x)] <- 0
  if (any(n == 0)) stop("반복이 없는 조건이 있어 로지스틱 회귀를 할 수 없습니다.")
  lc <- list(lev = lev, grid = grid, n = n, x = x, N = sum(n))
  lc$D0 <- -2 * ll_binom(sum(x), sum(n), sum(x) / sum(n))   # 영모형(절편만) 이탈도
  lc
}
ll_binom <- function(x, n, p) sum(ifelse(x > 0, x * log(p), 0) + ifelse(n - x > 0, (n - x) * log(1 - p), 0))
if (!exists("LOGIT_CC")) LOGIT_CC <- 0.5
adj_p <- function(x, n) {
  if (LOGIT_CC > 0) return((x + LOGIT_CC) / (n + 2 * LOGIT_CC))
  ifelse(x == 0 | x == n, (x + 0.5) / (n + 1), x / n)
}

# 로짓 θ 에서의 이항 로그우도 (극단적인 θ 에서도 안정적으로 계산)
ll_theta <- function(x, n, th) sum(x * plogis(th, log.p = TRUE) + (n - x) * plogis(-th, log.p = TRUE))

# Lθ = 0 제약 하 최대우도: θ = Nγ (N = 제약 공간의 정규직교 기저), 뉴턴-랩슨 + 걸음 크기 조절
#   로그우도가 θ 에 대해 오목하므로 최댓값은 하나 — 포화 모형 로짓을 제약 공간에 사영한 값에서 출발
constrained_max <- function(x, n, N, max_iter = 500, tol = 1e-10) {
  th0 <- qlogis((x + 0.5) / (n + 1))
  g  <- as.numeric(crossprod(N, th0))
  ll <- ll_theta(x, n, as.numeric(N %*% g))
  converged <- FALSE
  for (it in seq_len(max_iter)) {
    p    <- plogis(as.numeric(N %*% g))
    grad <- as.numeric(crossprod(N, x - n * p))
    H    <- crossprod(N, N * (n * p * (1 - p)))
    step <- tryCatch(solve(H, grad), error = function(e) grad)
    t <- 1
    repeat {
      g_new  <- g + t * step
      ll_new <- ll_theta(x, n, as.numeric(N %*% g_new))
      if ((is.finite(ll_new) && ll_new >= ll - 1e-12) || t < 1e-12) break
      t <- t / 2
    }
    g <- g_new; ll <- ll_new
    if (max(abs(t * step)) < tol || max(abs(grad)) < 1e-8) { converged <- TRUE; break }
  }
  list(ll = ll, converged = converged)
}

lr_test <- function(lc, L) {
  q <- nrow(L); k <- ncol(L)
  x <- lc$x + LOGIT_CC; n <- lc$n + 2 * LOGIT_CC                     # 셀 보정
  N <- qr.Q(qr(t(L)), complete = TRUE)[, (q + 1):k, drop = FALSE]   # Lθ = 0 인 θ 공간의 기저
  fit <- constrained_max(x, n, N)
  ll_sat  <- ll_binom(x, n, x / n)
  ll_null <- ll_binom(sum(x), sum(n), sum(x) / sum(n))
  # 제약 모형은 영모형(모든 셀 같은 비율)을 포함하므로 ℓ(제약) ≥ ℓ(영모형) 이어야 함 — 아니면 계산 실패
  if (!fit$converged || fit$ll < ll_null - 1e-6)
    warning(sprintf("로지스틱 우도비 검정 계산이 수렴하지 않았습니다 (df = %d). LOGIT_CC 를 확인하세요.", q))
  LR <- max(0, 2 * (ll_sat - fit$ll))
  data.frame(chisq = LR, df = q, p = pchisq(LR, q, lower.tail = FALSE), pR2 = LR / lc$D0)
}
logit_est <- function(lc, L) {
  pt <- adj_p(lc$x, lc$n); th <- qlogis(pt); v <- 1 / ((lc$n + 2 * LOGIT_CC) * pt * (1 - pt))
  est <- sum(L * th); se <- sqrt(sum(L^2 * v))
  list(est = est, se = se)
}
logit_effects <- function(lc) {
  bind_rows(lapply(names(TERMS), function(tm) {
    s <- term_spec(TERMS[[tm]])
    cbind(term = tm, lr_test(lc, build_L(lc, s$sf, s$int, s$mean)), peta2 = NA_real_)
  }))
}
pairwise_sf_logit <- function(lc, int = "avg", mean = "avg") {
  lv <- lc$lev$sf; cmb <- combn(length(lv), 2)
  out <- bind_rows(lapply(seq_len(ncol(cmb)), function(j) {
    v <- numeric(length(lv)); v[cmb[1, j]] <- 1; v[cmb[2, j]] <- -1
    L <- build_L(lc, v, int, mean); e <- logit_est(lc, L)
    cbind(level_a = lv[cmb[1, j]], level_b = lv[cmb[2, j]], OR = exp(e$est),
          OR_lo = exp(e$est - 1.96 * e$se), OR_hi = exp(e$est + 1.96 * e$se), lr_test(lc, L))
  }))
  out$p_adj <- p.adjust(out$p, P_ADJUST)
  out
}
# 주효과 사후분석: 한 요인의 수준 쌍 비교 (다른 두 요인은 로짓 척도에서 평균 = 가중하지 않은 주변평균)
#   교정은 요인마다 따로 (P_ADJUST, 요인당 비교 3개)
pairwise_main_logit <- function(lc, f) {
  lv <- lc$lev[[f]]; cmb <- combn(length(lv), 2)
  out <- bind_rows(lapply(seq_len(ncol(cmb)), function(j) {
    v <- numeric(length(lv)); v[cmb[1, j]] <- 1; v[cmb[2, j]] <- -1
    s <- list(sf = "avg", int = "avg", mean = "avg"); s[[f]] <- v
    L <- build_L(lc, s$sf, s$int, s$mean); e <- logit_est(lc, L)
    cbind(factor = f, level_a = lv[cmb[1, j]], level_b = lv[cmb[2, j]], OR = exp(e$est),
          OR_lo = exp(e$est - 1.96 * e$se), OR_hi = exp(e$est + 1.96 * e$se), lr_test(lc, L))
  }))
  out$p_adj <- p.adjust(out$p, P_ADJUST)
  out
}
fmt_main_posthoc <- function(pw, eff) {
  me <- eff[match(pw$factor, eff$term), ]
  data.frame(`주효과` = FACTOR_LAB[pw$factor],
             `주효과 LR χ²` = round(me$chisq, 2), `주효과 df` = me$df, `주효과 p` = fmt_p(me$p), `주효과 유의` = sig_mark(me$p),
             `비교` = sprintf("%s vs %s", pw$level_a, pw$level_b),
             `승산비(OR)` = signif(pw$OR, 4), `OR 95% 하한` = signif(pw$OR_lo, 4), `OR 95% 상한` = signif(pw$OR_hi, 4),
             `LR χ²` = round(pw$chisq, 2), df = pw$df, p = fmt_p(pw$p), `교정 p` = fmt_p(pw$p_adj),
             `유의(교정)` = sig_mark(pw$p_adj), check.names = FALSE)
}
# 주효과 사후분석 그림: 1×3 (채점함수 간격 / 경계모수 간격 / 문항 심각도), 주변평균 비율 ±95% CI,
#   문자 a·b·c = 그 요인 안의 쌍별 비교 (같은 문자 = 교정 후 차이 없음), 패널 왼쪽 위 = 주효과 χ²
plot_main_posthoc <- function(lc, eff, pw, info, ylab) {
  fs <- c("sf", "int", "mean")
  em <- bind_rows(lapply(fs, function(f) {
    e <- logit_emm_df(lc, f)
    e$letter <- cld_letters(e[[f]], e$est, pw[pw$factor == f, ])
    data.frame(factor = f, level = e[[f]], est = e$est, lo = e$lo, hi = e$hi, letter = e$letter)
  })) %>% mutate(y = info$tr(est), ylo = info$tr(lo), yhi = info$tr(hi),
                 x = factor(paste(factor, level, sep = "|"),
                            levels = unlist(lapply(fs, function(f) paste(f, lc$lev[[f]], sep = "|")))),
                 panel = factor(FACTOR_LAB[factor], levels = FACTOR_LAB[fs]))
  me <- eff[match(fs, eff$term), ]
  annot <- data.frame(panel = factor(FACTOR_LAB[fs], levels = FACTOR_LAB[fs]), label = chi_label(me$chisq, me$p))
  yr <- pad_range(c(em$ylo, em$yhi), include0 = info$zero, top = 0.3)
  ggplot(em, aes(x = x, y = y, group = factor)) +
    geom_errorbar(aes(ymin = ylo, ymax = yhi), width = 0.15, linewidth = 0.5) +
    geom_line(linewidth = 0.7) + geom_point(size = 2.2) +
    geom_text(aes(y = yhi, label = letter), vjust = -0.5, size = (FONT_PT - 1) / PT, family = FONT_FAMILY) +
    geom_text(data = annot, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
              hjust = -0.08, vjust = 1.4, size = (FONT_PT - 1) / PT, family = FONT_FAMILY, parse = TRUE) +
    scale_x_discrete(labels = function(x) sub("^.*\\|", "", x)) +
    facet_wrap(~ panel, nrow = 1, scales = "free_x", strip.position = "bottom") +
    coord_cartesian(ylim = yr) + labs(x = NULL, y = ylab) + theme_thesis() + pct_breaks(info) +
    theme(strip.placement = "outside", strip.background = element_blank(),
          strip.text = element_text(size = FONT_PT))
}

followup_logit <- function(lc, eff, forced = NULL) {
  followup_core(lc$lev, eff, function(L) lr_test(lc, L),
                function(int, mean) pairwise_sf_logit(lc, int, mean), forced,
                contraster = function(L) {
                  e <- logit_est(lc, L)
                  cbind(OR = exp(e$est), OR_lo = exp(e$est - 1.96 * e$se), OR_hi = exp(e$est + 1.96 * e$se),
                        lr_test(lc, L))
                })
}
# 그림용: 셀 또는 로짓 주변평균을 비율로 되돌린 값과 95% 신뢰구간
logit_emm_df <- function(lc, by) {
  cmb <- expand.grid(lc$lev[by], stringsAsFactors = FALSE)
  bind_rows(lapply(seq_len(nrow(cmb)), function(i) {
    s <- list(sf = "avg", int = "avg", mean = "avg")
    for (f in by) s[[f]] <- cmb[[f]][i]
    e <- logit_est(lc, build_L(lc, s$sf, s$int, s$mean))
    cbind(cmb[i, , drop = FALSE], est = plogis(e$est), lo = plogis(e$est - 1.96 * e$se),
          hi = plogis(e$est + 1.96 * e$se))
  }))
}
# 그림용 χ² 표기 (수식 표기 — 글꼴과 상관없이 위첨자 2 가 보이도록, geom_text(parse = TRUE))
chi_label <- function(chisq, p_adj) sprintf("chi^2 == \'%s%s\'", formatC(chisq, format = "f", digits = 2, big.mark = ","),
                                            ifelse(p_adj < ALPHA, sig_mark(p_adj), " (n.s.)"))

fmt_logit_effects <- function(eff, lc, fit = NULL) {
  out <- eff %>% transmute(`변동원` = vapply(term, term_label, ""), `LR χ²` = round(chisq, 2), df,
                           `유의` = sig_mark(p), p = fmt_p(p), `의사 R²` = round(pR2, 4))
  if (!is.null(fit))
    out <- bind_rows(out, data.frame(`변동원` = "전체 모형(영모형 대비)", `LR χ²` = round(fit$chisq, 2), df = fit$df,
                                     `유의` = sig_mark(fit$p), p = fmt_p(fit$p), `의사 R²` = round(fit$mcfadden, 4),
                                     check.names = FALSE))
  out
}
fmt_logit_sme <- function(sme) {
  if (is.null(sme) || !nrow(sme)) return(NULL)
  cond <- if (all(c("int", "mean") %in% names(sme)) && !"at_factor" %in% names(sme))
    sprintf("%s = %s, %s = %s", LAB$int, sme$int, LAB$mean, sme$mean)
  else sprintf("%s = %s", FACTOR_LAB[sme$at_factor], sme$at)
  data.frame(`조건` = cond,
             `효과` = if ("effect" %in% names(sme)) vapply(sme$effect, term_label, "") else LAB$sf,
             `LR χ²` = round(sme$chisq, 2), df = sme$df, p = fmt_p(sme$p), `교정 p` = fmt_p(sme$p_adj),
             `유의(교정)` = sig_mark(sme$p_adj), `의사 R²` = round(sme$pR2, 4), check.names = FALSE)
}
fmt_logit_pairs <- function(pw) {
  if (is.null(pw) || !nrow(pw)) return(NULL)
  at <- if (all(c("int", "mean") %in% names(pw))) sprintf("%s = %s, %s = %s", LAB$int, pw$int, LAB$mean, pw$mean)
        else if ("at_factor" %in% names(pw)) sprintf("%s = %s", FACTOR_LAB[pw$at_factor], pw$at) else "전체"
  data.frame(`조건` = at, `비교` = sprintf("%s %s vs %s", LAB$sf, pw$level_a, pw$level_b),
             `승산비(OR)` = signif(pw$OR, 4), `OR 95% 하한` = signif(pw$OR_lo, 4), `OR 95% 상한` = signif(pw$OR_hi, 4),
             `LR χ²` = round(pw$chisq, 2), df = pw$df, p = fmt_p(pw$p), `교정 p` = fmt_p(pw$p_adj),
             `유의(교정)` = sig_mark(pw$p_adj), check.names = FALSE)
}

# ── GEE 로지스틱 (GPCM vs NRM 짝 자료) ─────────────────────────────────────
gee_cells <- function(pairs_df) {
  lev  <- list(sf = levels(pairs_df$f_sf), int = levels(pairs_df$f_int), mean = levels(pairs_df$f_mean))
  grid <- expand.grid(f_sf = lev$sf, f_int = lev$int, f_mean = lev$mean, stringsAsFactors = FALSE)
  key  <- factor(paste(pairs_df$f_sf, pairs_df$f_int, pairs_df$f_mean, sep = "|"),
                 levels = paste(grid$f_sf, grid$f_int, grid$f_mean, sep = "|"))
  sm <- function(v) { r <- as.numeric(tapply(v, key, sum)); r[is.na(r)] <- 0; r }
  n  <- as.numeric(table(key))
  if (any(n == 0)) stop("반복이 없는 조건이 있어 GEE 로지스틱을 할 수 없습니다.")
  xg <- sm(pairs_df$y_gpcm); xn <- sm(pairs_df$y_nrm); xb <- sm(pairs_df$y_gpcm * pairs_df$y_nrm)
  pg <- adj_p(xg, n); pn <- adj_p(xn, n)
  nc <- n + 2 * LOGIT_CC                                  # 셀 보정한 반복 수
  vg <- 1 / (nc * pg * (1 - pg)); vn <- 1 / (nc * pn * (1 - pn))
  cv <- (xb / n - (xg / n) * (xn / n)) / (nc * pg * (1 - pg) * pn * (1 - pn))
  k <- length(n)
  th <- as.vector(rbind(qlogis(pg), qlogis(pn)))           # 셀마다 (GPCM, NRM)
  V  <- matrix(0, 2 * k, 2 * k)
  for (c in seq_len(k)) {
    i <- 2 * c - 1
    V[i, i] <- vg[c]; V[i + 1, i + 1] <- vn[c]; V[i, i + 1] <- V[i + 1, i] <- cv[c]
  }
  list(lev = lev, th = th, V = V, n = n, xg = xg, xn = xn)
}
# 모형 차원: "avg" = 두 모형 로짓 평균, "C" = NRM − GPCM, "gpcm"/"nrm" = 한 모형
model_vec <- function(m) switch(m, avg = c(0.5, 0.5), C = c(-1, 1), gpcm = c(1, 0), nrm = c(0, 1))
build_L2 <- function(gc, model, sf = "avg", int = "avg", mean = "avg") {
  kronecker(build_L(gc, sf, int, mean), matrix(model_vec(model), nrow = 1))
}
wald_test <- function(gc, L) {
  est <- as.numeric(L %*% gc$th)
  W <- as.numeric(t(est) %*% solve(L %*% gc$V %*% t(L), est))
  data.frame(chisq = W, df = nrow(L), p = pchisq(W, nrow(L), lower.tail = FALSE))
}
gee_effects <- function(gc) {
  btw <- bind_rows(lapply(names(TERMS), function(tm) {
    s <- term_spec(TERMS[[tm]])
    cbind(part = "개체간", term = tm, source = term_label(tm), wald_test(gc, build_L2(gc, "avg", s$sf, s$int, s$mean)))
  }))
  win <- bind_rows(
    cbind(part = "개체내", term = "model", source = LAB$model, wald_test(gc, build_L2(gc, "C"))),
    bind_rows(lapply(names(TERMS), function(tm) {
      s <- term_spec(TERMS[[tm]])
      cbind(part = "개체내", term = paste0("model:", tm), source = paste(LAB$model, term_label(tm), sep = " × "),
            wald_test(gc, build_L2(gc, "C", s$sf, s$int, s$mean)))
    })))
  bind_rows(btw, win)
}
# highest: 단순주효과를 볼 최고차 효과 (분산분석과 같은 효과로 고정하거나 GEE 결과로 정함)
followup_gee <- function(gc, highest) {
  if (!length(highest)) return(NULL)
  bind_rows(lapply(highest, function(tm) {
    fs  <- model_factors(tm)
    cmb <- if (length(fs)) expand.grid(gc$lev[fs], stringsAsFactors = FALSE) else data.frame(dummy = 1)
    out <- bind_rows(lapply(seq_len(nrow(cmb)), function(i) {
      s <- list(sf = "avg", int = "avg", mean = "avg")
      for (f in fs) s[[f]] <- cmb[[f]][i]
      Ld <- build_L2(gc, "C", s$sf, s$int, s$mean)
      d  <- as.numeric(Ld %*% gc$th); se <- sqrt(as.numeric(Ld %*% gc$V %*% t(Ld)))
      g  <- plogis(as.numeric(build_L2(gc, "gpcm", s$sf, s$int, s$mean) %*% gc$th))
      nn <- plogis(as.numeric(build_L2(gc, "nrm",  s$sf, s$int, s$mean) %*% gc$th))
      data.frame(effect = tm, sf = if ("sf" %in% fs) s$sf else "", int = if ("int" %in% fs) s$int else "",
                 mean = if ("mean" %in% fs) s$mean else "", gpcm = g, nrm = nn,
                 OR = exp(d), OR_lo = exp(d - 1.96 * se), OR_hi = exp(d + 1.96 * se),
                 chisq = (d / se)^2, df = 1, p = pchisq((d / se)^2, 1, lower.tail = FALSE))
    }))
    out$p_adj <- p.adjust(out$p, P_ADJUST)
    out
  }))
}

# =============================================================================
# 9. 로지스틱 회귀 — 전체 모형 효과크기와 3원 로지스틱 분석 묶음
# =============================================================================
# 전체 모형(모든 효과) vs 영모형(절편만)
#   LR χ²(26), McFadden R² = LR / 영모형 −2LL, Cox–Snell R² = 1 − exp(−LR / N),
#   Nagelkerke R² = Cox–Snell / 최댓값(1 − exp(−영모형 −2LL / N))
all_effects_L <- function(obj) do.call(rbind, lapply(names(TERMS), function(tm) {
  s <- term_spec(TERMS[[tm]]); build_L(obj, s$sf, s$int, s$mean)
}))
logit_model_fit <- function(lc) {
  r  <- lr_test(lc, all_effects_L(lc))
  cs <- 1 - exp(-r$chisq / lc$N)
  data.frame(chisq = r$chisq, df = r$df, p = r$p, mcfadden = r$chisq / lc$D0,
             coxsnell = cs, nagelkerke = cs / (1 - exp(-lc$D0 / lc$N)))
}
fmt_model_fit <- function(fit, test_name = "LR χ²") {
  out <- data.frame(`검정` = test_name, `χ²` = round(fit$chisq, 2), df = fit$df, p = fmt_p(fit$p),
                    `유의` = sig_mark(fit$p), `McFadden R²` = round(fit$mcfadden, 4),
                    `Cox–Snell R²` = round(fit$coxsnell, 4), `Nagelkerke R²` = round(fit$nagelkerke, 4),
                    check.names = FALSE)
  out
}
# GEE 전체 효과: 모든 효과(개체간 26 + 모형 1 + 모형 × 26 = 53) = 0 의 Wald χ²(53)
#   효과크기는 두 모형 응답을 독립으로 본 이항 로그우도로 계산한 기술 지표 (GEE 는 우도가 없음)
gee_model_fit <- function(gc) {
  Lb <- kronecker(all_effects_L(gc), matrix(model_vec("avg"), nrow = 1))
  Lw <- rbind(build_L2(gc, "C"), kronecker(all_effects_L(gc), matrix(model_vec("C"), nrow = 1)))
  w  <- wald_test(gc, rbind(Lb, Lw))
  x <- c(gc$xg, gc$xn) + LOGIT_CC; n <- c(gc$n, gc$n) + 2 * LOGIT_CC
  ll_sat <- ll_binom(x, n, x / n); ll_null <- ll_binom(sum(x), sum(n), sum(x) / sum(n))
  N  <- 2 * sum(gc$n); LR <- 2 * (ll_sat - ll_null); D0 <- -2 * ll_null
  cs <- 1 - exp(-LR / N)
  data.frame(chisq = w$chisq, df = w$df, p = w$p, mcfadden = LR / D0, coxsnell = cs,
             nagelkerke = cs / (1 - exp(-D0 / N)))
}

decide_type <- function(eff) {
  row <- function(tm) eff[eff$term == tm, ]
  if (is_sig(row("sf:int:mean"))) "three_way" else if (is_sig(row("sf:int")) || is_sig(row("sf:mean"))) "two_way" else
    if (is_sig(row("sf"))) "main" else "none"
}

# 3원 로지스틱 회귀 전체 (효과 검정, 전체 효과크기, 후속분석, 표, 그림, 요약)
#   reps: 반복 자료 (f_sf, f_int, f_mean, ycol), ycol: 0/1 종속변인 열, forced: 후속분석 고정 (NULL = 로지스틱 결과로)
#   main_posthoc = TRUE: 세 주효과(채점함수 간격·경계모수 간격·문항 심각도) 모두 사후분석(쌍별 대비) 추가
run_logit_3way <- function(reps, ycol, subdir, title, ylab = LAB$trans, forced = NULL, main_posthoc = FALSE) {
  info <- measure_info("trans")
  lc   <- logit_cells(reps, ycol)
  eff  <- logit_effects(lc)
  fitm <- logit_model_fit(lc)
  fu   <- followup_logit(lc, eff, forced)

  desc <- data.frame(lc$grid, n = lc$n, x = lc$x)
  save_table(desc %>% transmute(`채점함수 간격` = f_sf, `경계모수 간격` = f_int, `문항 심각도` = f_mean,
                                `반복 수` = n, `해당 반복 수` = x, `비율(%)` = round(100 * x / n, 2)), subdir, "descriptive")
  save_fig(plot_trans_bars(reps %>% group_by(f_sf, f_int, f_mean) %>%
                             summarise(value = 100 * mean(.data[[ycol]]), .groups = "drop"), ylab),
           subdir, "descriptive_3x3", H_3X3)
  save_table(fmt_logit_effects(eff, lc, fitm), subdir, "logistic")
  save_table(fmt_model_fit(fitm), subdir, "model_fit")
  if (!is.null(fu$sme))   save_table(fmt_logit_sme(fu$sme),   subdir, "simple_main_effects")
  if (!is.null(fu$sint))  save_table(fmt_logit_sme(fu$sint),  subdir, "simple_interactions")
  if (!is.null(fu$scontrast)) save_table(fmt_scontrast(fu$scontrast, logit = TRUE, sint = fu$sint), subdir, "simple_contrasts")
  if (!is.null(fu$pairs)) save_table(fmt_logit_pairs(fu$pairs), subdir, "pairwise")
  if (fu$type != "three_way" && !is.null(fu$sme_cells)) {
    save_table(fmt_logit_sme(fu$sme_cells),     subdir, "simple_main_effects_9cells")
    save_table(fmt_logit_pairs(fu$pairs_cells), subdir, "pairwise_9cells")
  }

  if (!is.null(fu$sme_cells)) {
    em <- add_letters(logit_emm_df(lc, c("sf", "int", "mean")), fu$pairs_cells, c("int", "mean"))
    annot <- fu$sme_cells %>% transmute(int, mean, label = chi_label(chisq, p_adj))
    save_fig(plot_sme_lines(em, info, ylab, "3x3", annot = annot), subdir, "simple_main_effects_3x3", H_3X3)
  }
  if (fu$type == "three_way") {
    for (eff2 in c("sf:int", "sf:mean")) {
      line_var  <- setdiff(TERMS[[eff2]], "sf")
      facet_var <- setdiff(c("int", "mean"), line_var)
      si <- fu$sint %>% filter(effect == eff2)
      annot2 <- data.frame(si$at, label = chi_label(si$chisq, si$p_adj)); names(annot2)[1] <- facet_var
      em2 <- logit_emm_df(lc, c("sf", "int", "mean"))
      save_fig(plot_sint_lines(em2, info, ylab, line_var, facet_var, annot2),
               subdir, paste0("simple_interaction_sf_x_", line_var, "_by_", facet_var), H_1X3 + 1.5)
      if (!is.null(fu$scontrast))   # 단순대비 그림 (x = 대비 변인, 행 = 채점함수 간격, 열 = 패널 변인)
        save_fig(plot_scontrast(em2, fu$scontrast, fu$sint, eff2, info, ylab), subdir,
                 paste0("simple_contrasts_", line_var, "_by_", facet_var), H_3X3 + 1)
    }
  } else if (fu$type == "two_way") {
    for (tm in unique(fu$sme$effect)) {
      m  <- setdiff(TERMS[[tm]], "sf")
      pw <- fu$pairs %>% filter(effect == tm); pw[[m]] <- pw$at
      em <- add_letters(logit_emm_df(lc, c("sf", m)), pw, m)
      sm <- fu$sme %>% filter(effect == tm)
      annot <- data.frame(sm$at, label = chi_label(sm$chisq, sm$p_adj)); names(annot)[1] <- m
      save_fig(plot_sme_lines(em, info, ylab, "1x3", facet_var = m, annot = annot), subdir,
               paste0("simple_main_effects_by_", m), H_1X3)
    }
  } else if (fu$type == "main") {
    em <- add_letters(logit_emm_df(lc, "sf"), fu$pairs, character(0))
    save_fig(plot_sme_lines(em, info, ylab, "none"), subdir, "posthoc_sf", 8, FIG_WIDTH_CM / 2)
  }

  mp_lines <- NULL
  if (main_posthoc) {
    pw_main <- bind_rows(lapply(c("sf", "int", "mean"), function(f) pairwise_main_logit(lc, f)))
    save_table(fmt_main_posthoc(pw_main, eff), subdir, "posthoc_main_effects")
    save_fig(plot_main_posthoc(lc, eff, pw_main, info, ylab), subdir, "posthoc_main_effects", H_1X3)
    mp_lines <- c("    주효과 사후분석 (쌍별 대비, 승산비, 교정 = 요인별 " %>% paste0(P_ADJUST, ")"),
                  sprintf("      %-12s %s vs %s: OR = %.3f, LR χ²(1) = %.2f, 교정 p %s", FACTOR_LAB[pw_main$factor],
                          pw_main$level_a, pw_main$level_b, pw_main$OR, pw_main$chisq,
                          ifelse(pw_main$p_adj < .001, "< .001", paste("=", fmt_p(pw_main$p_adj)))))
  }

  r3 <- eff[eff$term == "sf:int:mean", ]
  pv <- function(p) ifelse(p < .001, "< .001", paste("=", fmt_p(p)))
  lines <- c(sprintf("[%s] N = %d, 삼원상호작용 LR χ²(%d) = %.2f, p %s", title, lc$N, r3$df, r3$chisq, pv(r3$p)),
             sprintf("    → %s", fu$note),
             sprintf("    (로지스틱 결과만으로 정한 후속분석 유형: %s)", decide_type(eff)),
             sprintf("    %-40s LR χ²(%d) = %9.2f, p %s, 의사 R² = %.4f", vapply(eff$term, term_label, ""), eff$df,
                     eff$chisq, pv(eff$p), eff$pR2),
             sprintf("    %-40s LR χ²(%d) = %9.2f, p %s | McFadden R² = %.4f, Cox–Snell R² = %.4f, Nagelkerke R² = %.4f",
                     "전체 모형(영모형 대비)", fitm$df, fitm$chisq, pv(fitm$p), fitm$mcfadden, fitm$coxsnell, fitm$nagelkerke),
             mp_lines, "")
  list(lc = lc, eff = eff, fit = fitm, fu = fu, summary = lines)
}

# NRM 채점함수 전치 표시: 인접 채점함수 차이 ak_k − ak_{k−1} ≤ 0 (k ∈ SF_REV_POSITIONS) 이 하나라도 있음
flag_sf_rev <- function(df) {
  dak <- cbind(df$ak1 - df$ak0, df$ak2 - df$ak1, df$ak3 - df$ak2, df$ak4 - df$ak3)
  apply(dak[, SF_REV_POSITIONS, drop = FALSE] <= 0, 1, any)
}
