# =============================================================================
# 04_nrm_error.R  (simulation1/R_thesis)
# NRM 추정 결과의 Bias, RMSE — 반복 집합 세 가지로 나눠 각각 3원 분산분석과 후속분석 (GPCM 과 같은 절차)
#
# 반복 집합 (00_config.R)
#   all          : 수렴하고 b1~b4 가 계산된 반복 전체
#   excl_extreme : 극단값 제외 — |b̂_k − b_k| ≥ EXTREME_CUT (기본 10)
#                  EXTREME_UNIT = "rep"  : b1~b4 중 하나라도 극단값이면 반복 전체 제외 (기본)
#                                 "param": 분석하는 경계모수 값만 보고 제외
#   excl_sfrev   : 채점함수 전치 반복만 제외 — ak_k − ak_{k−1} ≤ 0 (k ∈ SF_REV_POSITIONS) 이 하나라도 있음
#
# 출력 (R_thesis/output/)
#   tables/nrm_<집합>_bias_b<k>/, tables/nrm_<집합>_rmse_b<k>/ — 02_gpcm.R 과 같은 표
#   figures/nrm_<집합>_bias_b<k>/, figures/nrm_<집합>_rmse_b<k>/ — 02_gpcm.R 과 같은 그림
#   tables/nrm_exclusions/exclusions.csv — 조건별 집합마다 남은 반복 수·제외 비율
#   tables/nrm_exclusions/extreme_list.csv — 극단값으로 잘려 나간 반복 하나하나 (참값·추정값·오차·추정 채점함수)
#   tables/nrm_exclusions/extreme_summary.csv — 조건 × 경계모수별 극단값 수·방향·크기
#   tables/nrm_exclusions/extreme_summary_overall.csv — 경계모수별 전체 집계 (크기 구간별 개수 포함)
#   figures/compare_error/compare_<bias|rmse>_b<k>.png        GPCM 과 NRM 세 집합을 한 그림에 (3×3)
#   figures/compare_error/compare_<bias|rmse>_b<k>_no_all.png  위에서 NRM(전체) 를 뺀 판
#   figures/compare_error/compare_<bias|rmse>_b<k>_groupA.png  GPCM 과 NRM(극단값 제외) 만 (y축 묶음 A 범위)
#     (all·no_all 판의 y축 = 묶음 A 와 묶음 B 범위를 합친 범위)
#   y_axis_report_nrm_error.txt — 그림마다 y축 범위와 실제 최솟값·최댓값, 범위 밖 값 수
#   tables/anova_overview_nrm_error.csv, summary_nrm_error.txt
# =============================================================================

source("R_thesis/00_functions.R", encoding = "UTF-8")
message("[04] NRM Bias·RMSE (세 반복 집합)")

if (!file.exists(file.path(DATA_DIR, "nrm_item1.rds"))) {
  message("  NRM 자료 없음 → 건너뜀 (R/15_nrm_estimation.R, R_thesis/01_collect_data.R 먼저 실행)")
} else {

nrm <- prepare_reps(readRDS(file.path(DATA_DIR, "nrm_item1.rds")))
dak <- cbind(nrm$ak1 - nrm$ak0, nrm$ak2 - nrm$ak1, nrm$ak3 - nrm$ak2, nrm$ak4 - nrm$ak3)
nrm$sf_rev <- apply(dak[, SF_REV_POSITIONS, drop = FALSE] <= 0, 1, any)
abs_err <- abs(as.matrix(nrm[, paste0("err_b", 1:4)]))
nrm$extreme_rep <- apply(abs_err >= EXTREME_CUT, 1, any)
gpcm <- prepare_reps(readRDS(file.path(DATA_DIR, "gpcm_item1.rds")))

SETS <- c(all = LAB$set_all, excl_extreme = LAB$set_excl_extreme, excl_sfrev = LAB$set_excl_sfrev)
set_reps <- function(set, param) nrm_set_reps(nrm, set, param)
SET_YGROUP <- c(all = "B", excl_extreme = "A", excl_sfrev = "B")   # Bias·RMSE y축 묶음

# ── 제외 현황 ───────────────────────────────────────────────────────────────
excl <- nrm %>% group_by(f_sf, f_int, f_mean) %>%
  summarise(n = n(), ext_rep = sum(extreme_rep), sfrev = sum(sf_rev),
            across(all_of(paste0("err_", PARAMS)), ~ sum(abs(.x) >= EXTREME_CUT), .names = "ext_{.col}"),
            .groups = "drop")
excl_tab <- excl %>% transmute(`채점함수 간격` = f_sf, `경계모수 간격` = f_int, `문항 심각도` = f_mean,
                               `전체 반복` = n,
                               `극단값 반복 수` = ext_rep, `극단값 제외 비율(%)` = round(100 * ext_rep / n, 2),
                               `채점함수 전치 반복 수` = sfrev, `채점함수 전치 제외 비율(%)` = round(100 * sfrev / n, 2))
for (pm in PARAMS) excl_tab[[sprintf("%s 극단값 수", pm)]] <- excl[[paste0("ext_err_", pm)]]
save_table(excl_tab, "nrm_exclusions", "exclusions")
message(sprintf("  전체 %d 반복 | 극단값(|오차| ≥ %g) 반복 %d (%.1f%%) | 채점함수 전치 반복 %d (%.1f%%)",
                nrow(nrm), EXTREME_CUT, sum(nrm$extreme_rep), 100 * mean(nrm$extreme_rep),
                sum(nrm$sf_rev), 100 * mean(nrm$sf_rev)))

# ── 극단값으로 잘려 나간 값 ─────────────────────────────────────────────────
#   EXTREME_UNIT = "rep"  : 어느 경계모수든 |오차| ≥ EXTREME_CUT 이면 반복 전체(b1~b4)가 빠짐
#                           → "함께 제외된 비극단값" = 그 반복에서 기준을 넘지 않았지만 같이 빠진 값
#   EXTREME_UNIT = "param": 기준을 넘은 값만 빠짐
ext_flag <- abs_err >= EXTREME_CUT
colnames(ext_flag) <- paste0("b", 1:4)
ext_which <- apply(ext_flag, 1, function(r) paste(names(r)[r], collapse = ", "))
ext_list <- nrm[nrm$extreme_rep, ] %>%
  mutate(which = ext_which[nrm$extreme_rep], max_abs = abs_err[nrm$extreme_rep, , drop = FALSE] %>% apply(1, max)) %>%
  arrange(f_sf, f_int, f_mean, desc(max_abs))
ext_list_tab <- ext_list %>% transmute(
  `채점함수 간격` = f_sf, `경계모수 간격` = f_int, `문항 심각도` = f_mean, `조건 코드` = cond_code, `반복 번호` = rep_id,
  `극단값 경계모수` = which, `최대 |오차|` = round(max_abs, 2),
  `b1 참값` = b1_true, `b1 추정값` = round(b1, 3), `b1 오차` = round(err_b1, 3),
  `b2 참값` = b2_true, `b2 추정값` = round(b2, 3), `b2 오차` = round(err_b2, 3),
  `b3 참값` = b3_true, `b3 추정값` = round(b3, 3), `b3 오차` = round(err_b3, 3),
  `b4 참값` = b4_true, `b4 추정값` = round(b4, 3), `b4 오차` = round(err_b4, 3),
  `기울기 a` = round(a1, 3), `채점함수 ak1` = round(ak1, 3), `ak2` = round(ak2, 3), `ak3` = round(ak3, 3),
  `채점함수 전치` = ifelse(sf_rev, "예", "아니오"), `경계모수 전치` = ifelse(transposed == 1, "예", "아니오"))
save_table(ext_list_tab, "nrm_exclusions", "extreme_list")

EXT_BREAKS <- unique(c(EXTREME_CUT, c(20, 50, 100)[c(20, 50, 100) > EXTREME_CUT], Inf))
EXT_BIN_LAB <- ifelse(is.infinite(EXT_BREAKS[-1]), sprintf("|오차| %g 이상", EXT_BREAKS[-length(EXT_BREAKS)]),
                      sprintf("|오차| %g~%g", EXT_BREAKS[-length(EXT_BREAKS)], EXT_BREAKS[-1]))
ext_stats <- function(d, pm) {   # d: 반복 묶음, pm: 경계모수
  e  <- d[[paste0("err_", pm)]]
  is_ext <- abs(e) >= EXTREME_CUT
  ee <- e[is_ext]
  out <- data.frame(n = length(e), n_ext = sum(is_ext), pct = 100 * mean(is_ext),
                    n_pos = sum(ee > 0), n_neg = sum(ee < 0),
                    e_min = if (length(ee)) min(ee) else NA, e_med = if (length(ee)) median(ee) else NA,
                    e_max = if (length(ee)) max(ee) else NA,
                    n_along = if (EXTREME_UNIT == "rep") sum(d$extreme_rep & !is_ext) else 0)
  bins <- table(cut(abs(ee), EXT_BREAKS, right = FALSE, labels = EXT_BIN_LAB))
  for (b in EXT_BIN_LAB) out[[b]] <- as.integer(bins[[b]])
  out
}
fmt_ext <- function(x) x %>% mutate(
  `극단값 비율(%)` = round(pct, 2), `과대(+) 수` = n_pos, `과소(−) 수` = n_neg,
  `극단 오차 최솟값` = round(e_min, 2), `극단 오차 중앙값` = round(e_med, 2), `극단 오차 최댓값` = round(e_max, 2),
  `함께 제외된 비극단값 수` = n_along) %>%
  rename(`전체 반복` = n, `극단값 수` = n_ext) %>%
  select(-pct, -n_pos, -n_neg, -e_min, -e_med, -e_max, -n_along) %>%
  relocate(all_of(EXT_BIN_LAB), .after = last_col()) %>%
  { if (EXTREME_UNIT == "rep") . else select(., -`함께 제외된 비극단값 수`) }   # "param" 이면 함께 제외 없음
ext_sum <- bind_rows(lapply(PARAMS, function(pm)
  nrm %>% group_by(f_sf, f_int, f_mean) %>% group_modify(~ ext_stats(.x, pm)) %>% ungroup() %>% mutate(param = pm)))
save_table(ext_sum %>% transmute(`채점함수 간격` = f_sf, `경계모수 간격` = f_int, `문항 심각도` = f_mean, `경계모수` = param,
                                 n, n_ext, pct, n_pos, n_neg, e_min, e_med, e_max, n_along, across(all_of(EXT_BIN_LAB))) %>%
             fmt_ext(), "nrm_exclusions", "extreme_summary")
ext_all <- bind_rows(lapply(PARAMS, function(pm) ext_stats(nrm, pm) %>% mutate(param = pm)),
                     data.frame(param = "반복 단위(b1~b4 중 하나라도)", n = nrow(nrm), n_ext = sum(nrm$extreme_rep),
                                pct = 100 * mean(nrm$extreme_rep), n_pos = NA, n_neg = NA, e_min = NA, e_med = NA,
                                e_max = NA, n_along = NA))
save_table(ext_all %>% relocate(param) %>% rename(`경계모수` = param) %>% fmt_ext(), "nrm_exclusions", "extreme_summary_overall")

ext_lines <- c(sprintf("  극단값(|오차| ≥ %g) — 경계모수별", EXTREME_CUT),
               sprintf("    %s: %d개 (%.2f%%), 과대 %d / 과소 %d, 극단 오차 %s%s", PARAMS,
                       ext_all$n_ext[seq_along(PARAMS)], ext_all$pct[seq_along(PARAMS)],
                       ext_all$n_pos[seq_along(PARAMS)], ext_all$n_neg[seq_along(PARAMS)],
                       ifelse(ext_all$n_ext[seq_along(PARAMS)] > 0,
                              sprintf("%.2f ~ %.2f (중앙값 %.2f)", ext_all$e_min[seq_along(PARAMS)],
                                      ext_all$e_max[seq_along(PARAMS)], ext_all$e_med[seq_along(PARAMS)]), "없음"),
                       if (EXTREME_UNIT == "rep") sprintf(", 함께 제외된 비극단값 %d", ext_all$n_along[seq_along(PARAMS)]) else ""))

# ── 집합 × 경계모수 × Bias·RMSE 분석 ───────────────────────────────────────
results <- list()
for (set in names(SETS)) for (pm in PARAMS) for (ms in c("bias", "rmse")) {
  r <- set_reps(set, pm)
  key <- sprintf("nrm_%s_%s_%s", set, ms, pm)
  results[[key]] <- tryCatch(
    run_between_analysis(r, ms, pm, key, sprintf("%s %s %s", SETS[[set]], ifelse(ms == "bias", "Bias", "RMSE"), pm),
                         ygroup = SET_YGROUP[[set]], yset = set),
    error = function(e) { message("  [오류] ", key, ": ", conditionMessage(e)); NULL })
}
results <- Filter(Negate(is.null), results)

overview <- bind_rows(lapply(results, `[[`, "overview")) %>%
  transmute(`분석` = analysis, `변동원` = source, df1, df2, F = round(F, 2), `유의` = sig_mark(p), p = fmt_p(p),
            `편η²` = round(peta2, 4))
save_table(overview, ".", "anova_overview_nrm_error")
ycheck <- bind_rows(lapply(results, `[[`, "ycheck"))

# ── GPCM 과 NRM 세 집합 비교 그림 ──────────────────────────────────────────
SERIES <- c(LAB$gpcm, unname(SETS))
for (pm in PARAMS) for (ms in c("bias", "rmse")) {
  info <- measure_info(ms)
  d <- bind_rows(describe_cells(gpcm, ms, pm) %>% mutate(series = LAB$gpcm),
                 bind_rows(lapply(names(SETS), function(s)
                   describe_cells(set_reps(s, pm), ms, pm) %>% mutate(series = SETS[[s]])))) %>%
    mutate(series = factor(series, levels = SERIES))
  vA <- d$value[d$series %in% c(LAB$gpcm, LAB$set_excl_extreme)]
  yA <- y_axis(ms, "A", vA, check = vA); yB <- y_axis(ms, "B")
  yU <- list(lim = range(c(yA$lim, yB$lim)), group = "A+B", fixed = yA$fixed && yB$fixed)
  stepU <- max(diff(yA$breaks[1:2]), diff(yB$breaks[1:2]))
  yU$breaks <- seq(floor(yU$lim[1] / stepU) * stepU, yU$lim[2], by = stepU)
  for (variant in c("all", "no_all", "groupA")) {
    dd <- switch(variant, all = d,
                 no_all = d %>% filter(series != LAB$set_all),
                 groupA = d %>% filter(series %in% c(LAB$gpcm, LAB$set_excl_extreme)))
    yax <- if (variant == "groupA") yA else yU   # groupA: GPCM·NRM(극단값 제외) 값으로 Bias 방향 결정
    if (!y_fits(yax$lim, dd$value)) {             # 고정 범위에 다 담기지 않으면 이 그림 값으로 자동
      a <- auto_axis(dd$value, ms); yax <- list(lim = a$lim, breaks = a$breaks, fixed = FALSE, group = yax$group, dir = "fallback")
    }
    ycheck <- bind_rows(ycheck, y_check(sprintf("비교 그림 %s %s (%s)", ms, pm, variant), ms, yax, dd$value))
    pd <- position_dodge(width = 0.3)
    p <- ggplot(dd, aes(x = f_sf, y = value, group = series, colour = series, linetype = series, shape = series)) +
      { if (info$zero) geom_hline(yintercept = 0, colour = "grey55", linewidth = 0.4) } +
      geom_line(linewidth = 0.7, position = pd) + geom_point(size = 2.1, position = pd) +
      series_scales(SERIES, NULL) +
      coord_cartesian(ylim = yax$lim) + y_scale(yax) +
      facet_3x3() + labs(x = LAB$sf, y = paste0(info$lab, " (", pm, ")")) + theme_thesis() +
      guides(colour = guide_legend(nrow = 2, byrow = TRUE), linetype = guide_legend(nrow = 2, byrow = TRUE),
             shape = guide_legend(nrow = 2, byrow = TRUE))
    save_fig(p, "compare_error", sprintf("compare_%s_%s%s", ms, pm, ifelse(variant == "all", "", paste0("_", variant))),
             H_3X3 + 1)
  }
}

summ <- c(sprintf("NRM Bias·RMSE 분석 요약 — α = %.2f, 교정 = %s, 극단값 기준 |오차| ≥ %g (%s 단위), 채점함수 전치 위치 k = %s",
                  ALPHA, P_ADJUST, EXTREME_CUT, ifelse(EXTREME_UNIT == "rep", "반복", "경계모수 값"),
                  paste(SF_REV_POSITIONS, collapse = ",")),
          sprintf("  전체 %d 반복: 극단값 반복 %d (%.1f%%), 채점함수 전치 반복 %d (%.1f%%)",
                  nrow(nrm), sum(nrm$extreme_rep), 100 * mean(nrm$extreme_rep), sum(nrm$sf_rev), 100 * mean(nrm$sf_rev)),
          ext_lines, "  (잘려 나간 반복 목록: tables/nrm_exclusions/extreme_list.csv, 집계: extreme_summary*.csv)",
          "", vapply(results, `[[`, "", "summary"))
write_summary(summ, "summary_nrm_error")
write_y_report(ycheck, "y_axis_report_nrm_error")
message(paste(summ, collapse = "\n"))
}
