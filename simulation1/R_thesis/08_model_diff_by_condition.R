# =============================================================================
# 08_model_diff_by_condition.R  (simulation1/R_thesis)
# GPCM 과 NRM 의 전치 발생 비율 차이 — 27개 조건마다 따로 검정
#   (사원상호작용 검정 대신 쓰는 분석. 03·05 의 기존 분석은 그대로 둠)
#
# 자료: 같은 응답 자료(반복)를 두 모형으로 추정했으므로 조건마다 GPCM·NRM 전치 여부가 짝을 이룸
#       → 두 모형 모두 분석 가능한 반복만 씀 (03 과 같은 짝 자료)
#
# 조건마다 2×2 표 (반복 n개)
#                     NRM 전치   NRM 전치 없음
#   GPCM 전치            a            b          b = GPCM 만 전치
#   GPCM 전치 없음       c            d          c = NRM 만 전치
#   GPCM 비율 = (a + b)/n, NRM 비율 = (a + c)/n, 차이(NRM − GPCM) = (c − b)/n
#
# 검정 (CELL_TEST)
#   "mcnemar" (기본, 짝 자료): McNemar 검정  χ² = (c − b)² / (b + c), df = 1
#             불일치 쌍 b + c < MCNEMAR_EXACT_MIN 이면 정확검정(이항검정, c ~ Bin(b + c, 0.5))의 p 를 씀
#             (정확검정 조건은 χ² 통계량 칸을 비움 — 검정 근거는 표의 "NRM만 전치" 수와 "GPCM만 전치" 수)
#             95% 신뢰구간: 차이 ± 1.96 × SE,  SE = √(b + c − (c − b)²/n) / n
#             효과크기: 조건부 승산비 = c / b (NRM 만 전치 / GPCM 만 전치, 0 이 있으면 둘 다 +0.5)
#   "ztest"   (두 비율이 독립이라고 볼 때): 두 비율 z 검정 (합동 비율), 95% 신뢰구간은 비합동 SE
#             짝 자료의 상관을 무시하므로 참고용
# 다중비교: 27개 검정에 P_ADJUST (00_config.R, 기본 bonferroni) 교정
#
# 출력 (R_thesis/output/)
#   tables/model_diff_by_condition/cell_tests.csv   조건별 비율·차이·신뢰구간·검정 결과
#   figures/model_diff_by_condition/cell_tests_3x3.png
#       3×3 (행 = 문항 심각도, 열 = 경계모수 간격, x = 채점함수 간격), 막대 = 차이(NRM − GPCM, %p),
#       오차막대 = 95% 신뢰구간, 막대 끝 표시 = 교정 후 유의 (*, **, ***, n.s.)
#       0 위 = NRM 이 더 높음(짙은 회색), 아래 = GPCM 이 더 높음(흰색) — 03 의 차이 그림과 같은 모양
#   summary_model_diff_by_condition.txt
# =============================================================================

source("R_thesis/00_functions.R", encoding = "UTF-8")
message("[08] 조건별 전치 비율 차이 검정 (GPCM vs NRM, 27개 조건)")
SUB <- "model_diff_by_condition"

# ── 설정 ────────────────────────────────────────────────────────────────────
CELL_TEST <- "mcnemar"      # "mcnemar" (짝 자료, 기본) / "ztest" (독립 두 비율, 참고용)
MCNEMAR_EXACT_MIN <- 25     # 불일치 쌍이 이보다 적으면 정확검정 p (0 이면 항상 χ²)
CI_LEVEL <- 0.95

if (!file.exists(file.path(DATA_DIR, "nrm_item1.rds"))) {
  message("  NRM 자료 없음 → 건너뜀")
} else {

g <- prepare_reps(readRDS(file.path(DATA_DIR, "gpcm_item1.rds")))
n <- prepare_reps(readRDS(file.path(DATA_DIR, "nrm_item1.rds")))
pairs_df <- inner_join(g %>% select(cond_code, rep_id, f_sf, f_int, f_mean, y_gpcm = transposed),
                       n %>% select(cond_code, rep_id, y_nrm = transposed),
                       by = c("cond_code", "rep_id"))
message(sprintf("  짝이 맞는 반복 %d개", nrow(pairs_df)))

z <- qnorm(1 - (1 - CI_LEVEL) / 2)
cell <- pairs_df %>% group_by(f_sf, f_int, f_mean) %>%
  summarise(n = n(), a = sum(y_gpcm == 1 & y_nrm == 1), b = sum(y_gpcm == 1 & y_nrm == 0),
            c = sum(y_gpcm == 0 & y_nrm == 1), d = sum(y_gpcm == 0 & y_nrm == 0), .groups = "drop") %>%
  mutate(p_g = (a + b) / n, p_n = (a + c) / n, diff = p_n - p_g)

if (CELL_TEST == "mcnemar") {
  cell <- cell %>% mutate(
    disc  = b + c,
    se    = sqrt(pmax(b + c - (c - b)^2 / n, 0)) / n,
    stat  = ifelse(disc > 0, (c - b)^2 / disc, NA_real_),
    exact = disc < MCNEMAR_EXACT_MIN,
    p     = mapply(function(b, c, disc, exact, stat) {
      if (disc == 0) return(1)
      if (exact) binom.test(c, disc, 0.5)$p.value else pchisq(stat, 1, lower.tail = FALSE)
    }, b, c, disc, exact, stat),
    or    = ifelse(b == 0 | c == 0, (c + 0.5) / (b + 0.5), c / b),
    test  = ifelse(disc == 0, "불일치 없음", ifelse(exact, "정확검정", "χ²")),
    # 정확검정은 χ² 통계량을 쓰지 않음 (검정 근거 = NRM만 전치 수 c ~ Bin(b + c, 0.5)) → χ² 칸은 비움
    stat  = ifelse(exact, NA_real_, stat))
} else {
  cell <- cell %>% mutate(
    pool = (2 * a + b + c) / (2 * n),
    stat = ifelse(pool > 0 & pool < 1, diff / sqrt(pool * (1 - pool) * 2 / n), NA_real_),
    p    = ifelse(is.na(stat), 1, 2 * pnorm(-abs(stat))),
    se   = sqrt(p_g * (1 - p_g) / n + p_n * (1 - p_n) / n),
    or   = ((a + c + 0.5) / (b + d + 0.5)) / ((a + b + 0.5) / (c + d + 0.5)),
    test = "z")
}
cell <- cell %>% mutate(lo = diff - z * se, hi = diff + z * se,
                        p_adj = p.adjust(p, method = P_ADJUST))

stat_name <- if (CELL_TEST == "mcnemar") "McNemar χ²" else "z"
or_name   <- if (CELL_TEST == "mcnemar") "조건부 승산비(NRM만/GPCM만)" else "승산비(NRM/GPCM)"
tab <- cell %>% transmute(
  `채점함수 간격` = f_sf, `경계모수 간격` = f_int, `문항 심각도` = f_mean, `반복 수` = n,
  `GPCM 전치(%)` = round(100 * p_g, 2), `NRM 전치(%)` = round(100 * p_n, 2),
  `차이(NRM − GPCM, %p)` = round(100 * diff, 2),
  `95% CI 하한(%p)` = round(100 * lo, 2), `95% CI 상한(%p)` = round(100 * hi, 2))
if (CELL_TEST == "mcnemar")
  tab <- tab %>% mutate(`둘 다 전치` = cell$a, `GPCM만 전치` = cell$b, `NRM만 전치` = cell$c,
                        `둘 다 전치 없음` = cell$d, `검정` = cell$test)
tab[[stat_name]] <- round(cell$stat, 2)
tab$p <- fmt_p(cell$p); tab$`교정 p` <- fmt_p(cell$p_adj); tab$`유의(교정)` <- sig_mark(cell$p_adj)
tab[[or_name]] <- round(cell$or, 3)
names(tab) <- sub("^95%", paste0(round(100 * CI_LEVEL), "%"), names(tab))
save_table(tab, SUB, "cell_tests")

# ── 그림: 조건별 차이와 신뢰구간, 교정 후 유의 표시 ────────────────────────────
dfig <- cell %>% mutate(diff = 100 * diff, lo = 100 * lo, hi = 100 * hi, side = diff_side(diff),
                        label = sig_mark(p_adj), ylab = ifelse(diff >= 0, hi, lo),
                        vj = ifelse(diff >= 0, -0.4, 1.4))
p <- ggplot(dfig, aes(x = f_sf, y = diff, fill = side)) + diff_layers() +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.2, linewidth = 0.4) +
  geom_text(aes(y = ylab, label = label, vjust = vj), size = (FONT_PT - 2) / PT, family = FONT_FAMILY) +
  diff_scale_y(c(dfig$lo, dfig$hi)) + facet_3x3() + labs(x = LAB$sf, y = DIFF_AXIS)
save_fig(p, SUB, "cell_tests_3x3", H_3X3 + 1)

# ── 요약 ────────────────────────────────────────────────────────────────────
sig <- cell$p_adj < ALPHA
lines <- c(sprintf("조건별 전치 비율 차이 검정 (GPCM vs NRM, 짝이 맞는 반복 %d개, %s, 교정 = %s, α = %.2f)",
                   nrow(pairs_df), if (CELL_TEST == "mcnemar") "McNemar 검정" else "두 비율 z 검정",
                   P_ADJUST, ALPHA),
           sprintf("  교정 후 유의한 조건: %d / %d  (NRM 이 더 높음 %d, GPCM 이 더 높음 %d)",
                   sum(sig), nrow(cell), sum(sig & cell$diff > 0), sum(sig & cell$diff < 0)), "",
           sprintf("  채점함수 %-5s 경계모수 간격 %-4s 심각도 %-4s  GPCM %6.2f%%  NRM %6.2f%%  차이 %+7.2f%%p  %s = %8.2f  교정 p %s %s",
                   cell$f_sf, cell$f_int, cell$f_mean, 100 * cell$p_g, 100 * cell$p_n, 100 * cell$diff,
                   if (CELL_TEST == "mcnemar") "χ²" else "z", cell$stat, fmt_p(cell$p_adj), sig_mark(cell$p_adj)))
if (CELL_TEST == "mcnemar") {
  i <- which(cell$test != "χ²")   # 정확검정·불일치 없음 조건은 통계량 대신 불일치 쌍을 적음
  lines[3 + i] <- sprintf("  채점함수 %-5s 경계모수 간격 %-4s 심각도 %-4s  GPCM %6.2f%%  NRM %6.2f%%  차이 %+7.2f%%p  %s (GPCM만 %d, NRM만 %d)  교정 p %s %s",
                          cell$f_sf[i], cell$f_int[i], cell$f_mean[i], 100 * cell$p_g[i], 100 * cell$p_n[i],
                          100 * cell$diff[i], cell$test[i], cell$b[i], cell$c[i], fmt_p(cell$p_adj[i]),
                          sig_mark(cell$p_adj[i]))
}
write_summary(lines, "summary_model_diff_by_condition")
message(paste(lines[1:2], collapse = "\n"))
}
