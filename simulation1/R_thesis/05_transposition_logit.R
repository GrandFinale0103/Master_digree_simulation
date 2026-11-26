# =============================================================================
# 05_transposition_logit.R  (simulation1/R_thesis)
# 경계모수 전치 발생 비율 — 로지스틱 회귀 버전 (02·03번 분산분석과 같은 가설, 같은 후속분석)
#
# 1) GPCM 전치: 3원 로지스틱 회귀 (채점함수 간격 × 경계모수 간격 × 문항 심각도)
#    효과 검정 = 우도비(LR) χ² (Type III, 로짓 척도 가중하지 않은 주변평균) — 00_functions.R 8절
#    후속분석: 단순주효과, 단순상호작용, 채점함수 간격 쌍별 비교 (LR χ², 승산비), 교정 P_ADJUST
# 2) GPCM vs NRM 전치: GEE 로지스틱 (반복 = 군집, 개체내 요인 = 추정 모형) — Wald χ²
#    후속분석: 모형이 들어간 최고차 효과의 수준 조합별 모형 차이 (승산비 NRM/GPCM, Wald χ²)
# 후속분석을 무엇으로 할지: 00_config.R 의 LOGIT_FOLLOWUP
#   "anova" (기본): 분산분석에서 진행한 후속분석과 같은 검정 / "own": 로지스틱 결과로 따로 판단
#
# 출력 (R_thesis/output/)
#   tables/gpcm_transposition_logit/
#     logistic.csv              3원 로지스틱 회귀 효과 검정 (LR χ², df, p, 의사 R²)
#     simple_main_effects.csv   단순주효과 (LR χ²)        ┐
#     simple_interactions.csv   단순상호작용 (LR χ²)       │ 분산분석에서 진행한 것과 같은 검정
#     pairwise.csv              쌍별 비교 (승산비, LR χ²)  ┘
#     anova_vs_logit.csv        효과별 분산분석 F 와 로지스틱 χ² 의 유의성 비교
#   figures/gpcm_transposition_logit/  — 02번 그림과 같은 배치 (값 = 로짓에서 되돌린 비율 ±95% CI, χ² 표기)
#   tables/nrm_transposition_logit/
#     gee_wald.csv              GEE 로지스틱 효과 검정 (Wald χ²)
#     simple_effects_model.csv  모형 차이 단순주효과 (GPCM·NRM 비율, 승산비 NRM/GPCM, Wald χ²)
#     anova_vs_logit.csv        혼합분산분석 F 와 GEE χ² 의 유의성 비교
#   figures/nrm_transposition_logit/simple_effects_*.png — 03번 그림과 같은 배치
#   summary_transposition_logit.txt
# =============================================================================

source("R_thesis/00_functions.R", encoding = "UTF-8")
if (!exists("LOGIT_FOLLOWUP")) LOGIT_FOLLOWUP <- "anova"
message("[05] 전치 발생 비율 — 로지스틱 회귀")

g <- prepare_reps(readRDS(file.path(DATA_DIR, "gpcm_item1.rds")))
info <- measure_info("trans")
summ <- c(sprintf("전치 발생 비율 로지스틱 회귀 — α = %.2f, 교정 = %s, 후속분석 = %s", ALPHA, P_ADJUST,
                  ifelse(LOGIT_FOLLOWUP == "anova", "분산분석에서 진행한 것과 같은 검정", "로지스틱 결과로 판단")), "")

compare_sig <- function(a_tab, l_tab) {   # a_tab: term, source, F, p / l_tab: term, chisq, p
  inner_join(a_tab, l_tab, by = "term", suffix = c("_a", "_l")) %>%
    transmute(`변동원` = source, `분산분석 F` = round(F, 2), `분산분석 p` = fmt_p(p_a), `분산분석 유의` = sig_mark(p_a),
              `로지스틱 χ²` = round(chisq, 2), `로지스틱 p` = fmt_p(p_l), `로지스틱 유의` = sig_mark(p_l),
              `판정 일치` = ifelse((p_a < ALPHA) == (p_l < ALPHA), "일치", "불일치"))
}

# =============================================================================
# 1. GPCM 전치 — 3원 로지스틱 회귀
# =============================================================================
SUB <- "gpcm_transposition_logit"
lc    <- logit_cells(g)
eff_l <- logit_effects(lc)
fit_a <- anova_fit(g, "transposed"); eff_a <- anova_effects(fit_a); fu_a <- followup_between(fit_a, eff_a)
forced <- if (LOGIT_FOLLOWUP == "anova") list(type = fu_a$type, two = fu_a$two) else NULL
fu_l  <- followup_logit(lc, eff_l, forced)
rowl  <- function(tm) eff_l[eff_l$term == tm, ]   # 로지스틱만으로 후속분석을 정했을 때의 유형
own   <- if (is_sig(rowl("sf:int:mean"))) "three_way" else if (is_sig(rowl("sf:int")) || is_sig(rowl("sf:mean"))) "two_way" else
         if (is_sig(rowl("sf"))) "main" else "none"

save_table(fmt_logit_effects(eff_l, lc), SUB, "logistic")
if (!is.null(fu_l$sme))   save_table(fmt_logit_sme(fu_l$sme),   SUB, "simple_main_effects")
if (!is.null(fu_l$sint))  save_table(fmt_logit_sme(fu_l$sint),  SUB, "simple_interactions")
if (!is.null(fu_l$pairs)) save_table(fmt_logit_pairs(fu_l$pairs), SUB, "pairwise")
save_table(compare_sig(eff_a %>% mutate(source = vapply(term, term_label, "")) %>% select(term, source, F, p),
                       eff_l %>% select(term, chisq, p)), SUB, "anova_vs_logit")

# 그림 (02번과 같은 배치·같은 그림 이름)
ylab <- info$lab
if (fu_l$type == "three_way") {
  em <- add_letters(logit_emm_df(lc, c("sf", "int", "mean")), fu_l$pairs, c("int", "mean"))
  annot <- fu_l$sme %>% transmute(int, mean, label = chi_label(chisq, p_adj))
  save_fig(plot_sme_lines(em, info, ylab, "3x3", annot = annot), SUB, "simple_main_effects_3x3", H_3X3)
  for (eff2 in c("sf:int", "sf:mean")) {
    line_var  <- setdiff(TERMS[[eff2]], "sf")
    facet_var <- setdiff(c("int", "mean"), line_var)
    si <- fu_l$sint %>% filter(effect == eff2)
    annot2 <- data.frame(si$at, label = chi_label(si$chisq, si$p_adj)); names(annot2)[1] <- facet_var
    save_fig(plot_sint_lines(logit_emm_df(lc, c("sf", "int", "mean")), info, ylab, line_var, facet_var, annot2),
             SUB, paste0("simple_interaction_sf_x_", line_var, "_by_", facet_var), H_1X3 + 1.5)
  }
} else if (fu_l$type == "two_way") {
  for (tm in unique(fu_l$sme$effect)) {
    m  <- setdiff(TERMS[[tm]], "sf")
    pw <- fu_l$pairs %>% filter(effect == tm); pw[[m]] <- pw$at
    em <- add_letters(logit_emm_df(lc, c("sf", m)), pw, m)
    sm <- fu_l$sme %>% filter(effect == tm)
    annot <- data.frame(sm$at, label = chi_label(sm$chisq, sm$p_adj)); names(annot)[1] <- m
    save_fig(plot_sme_lines(em, info, ylab, "1x3", facet_var = m, annot = annot), SUB,
             paste0("simple_main_effects_by_", m), H_1X3)
  }
} else if (fu_l$type == "main") {
  em <- add_letters(logit_emm_df(lc, "sf"), fu_l$pairs, character(0))
  save_fig(plot_sme_lines(em, info, ylab, "none"), SUB, "posthoc_sf", 8, FIG_WIDTH_CM / 2)
}

r3 <- eff_l[eff_l$term == "sf:int:mean", ]
summ <- c(summ, sprintf("[GPCM 전치 — 로지스틱] N = %d, 삼원상호작용 LR χ²(%d) = %.2f, p %s", lc$N, r3$df, r3$chisq,
                        ifelse(r3$p < .001, "< .001", paste("=", fmt_p(r3$p)))),
          sprintf("    → %s", fu_l$note),
          sprintf("    (분산분석 후속분석 유형: %s / 로지스틱만으로 정하면: %s)", fu_a$type, own),
          sprintf("    %-40s LR χ²(%d) = %9.2f, p %s, 의사 R² = %.4f", vapply(eff_l$term, term_label, ""), eff_l$df,
                  eff_l$chisq, ifelse(eff_l$p < .001, "< .001", paste("=", fmt_p(eff_l$p))), eff_l$pR2), "")

# =============================================================================
# 2. GPCM vs NRM 전치 — GEE 로지스틱 (혼합분산분석의 로지스틱 버전)
# =============================================================================
if (!file.exists(file.path(DATA_DIR, "nrm_item1.rds"))) {
  message("  NRM 자료 없음 → GEE 로지스틱 건너뜀")
} else {
  SUB2 <- "nrm_transposition_logit"
  n <- prepare_reps(readRDS(file.path(DATA_DIR, "nrm_item1.rds")))
  pairs_df <- inner_join(g %>% select(cond_code, rep_id, f_sf, f_int, f_mean, y_gpcm = transposed),
                         n %>% select(cond_code, rep_id, y_nrm = transposed), by = c("cond_code", "rep_id"))
  gc    <- gee_cells(pairs_df)
  eff_g <- gee_effects(gc)
  mx    <- mixed_anova(pairs_df); fu_m <- followup_mixed(mx)
  own_highest <- highest_model_terms(eff_g$term[eff_g$part == "개체내" & eff_g$p < ALPHA])
  highest <- if (LOGIT_FOLLOWUP == "anova") fu_m$highest else own_highest
  sme_g <- followup_gee(gc, highest)

  save_table(eff_g %>% transmute(`구분` = part, `변동원` = source, `Wald χ²` = round(chisq, 2), df,
                                 `유의` = sig_mark(p), p = fmt_p(p)), SUB2, "gee_wald")
  a_tab <- mx$table %>% filter(!grepl("^error", term)) %>% select(term, source, F, p)
  save_table(compare_sig(a_tab, eff_g %>% select(term, chisq, p)), SUB2, "anova_vs_logit")
  if (!is.null(sme_g)) {
    save_table(sme_g %>% transmute(
      `효과` = ifelse(effect == "model", LAB$model,
                      paste(LAB$model, vapply(sub("^model:", "", effect), function(t) if (t == "model") "" else term_label(t), ""),
                            sep = " × ")),
      `채점함수 간격` = sf, `경계모수 간격` = int, `문항 심각도` = mean,
      `GPCM(%)` = round(100 * gpcm, 2), `NRM(%)` = round(100 * nrm, 2),
      `승산비(NRM/GPCM)` = signif(OR, 4), `OR 95% 하한` = signif(OR_lo, 4), `OR 95% 상한` = signif(OR_hi, 4),
      `Wald χ²` = round(chisq, 2), df, p = fmt_p(p), `교정 p` = fmt_p(p_adj), `유의(교정)` = sig_mark(p_adj)),
      SUB2, "simple_effects_model")
    plot_model_effects(sme_g, highest, SUB2)
  }
  summ <- c(summ, sprintf("[GPCM vs NRM 전치 — GEE 로지스틱] 짝이 맞는 반복 %d개", nrow(pairs_df)),
            sprintf("    %-45s Wald χ²(%d) = %9.2f, p %s", eff_g$source, eff_g$df, eff_g$chisq,
                    ifelse(eff_g$p < .001, "< .001", paste("=", fmt_p(eff_g$p)))),
            sprintf("    → 모형 차이 단순주효과를 본 효과: %s", if (length(highest)) paste(highest, collapse = ", ") else "없음"),
            sprintf("    (혼합분산분석 최고차 효과: %s / GEE 만으로 정하면: %s)",
                    paste(fu_m$highest, collapse = ", "), paste(own_highest, collapse = ", ")))
}

write_summary(summ, "summary_transposition_logit")
message(paste(summ, collapse = "\n"))
