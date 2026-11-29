# =============================================================================
# 06_nrm_histograms.R  (simulation1/R_thesis)
# NRM 경계모수 추정치의 히스토그램 — 추정치가 얼마나 퍼져 있는지, 극단값을 자르면 어디가 잘리는지
#
# 그림 하나 = 경계모수 하나 × 채점함수 간격 하나, 3×3 패널 (행 = 문항 심각도, 열 = 경계모수 간격)
#   세로선: 진모수(실선), 추정치 평균(파선)
#   x축 아래 짧은 눈금(rug) = 추정치 하나하나 — 막대로는 보이지 않는 몇 개짜리 극단값도 보이게
#
# 두 가지 판 (x축·구간이 같아 나란히 비교 가능)
#   hist_<b>_sf<간격>.png          : 전체 추정치
#   hist_<b>_sf<간격>_extreme.png  : 같은 히스토그램에 극단값 제외를 표시
#       회색 띠    = 잘리는 구간 (진모수 ± EXTREME_CUT 바깥, 쇄선 = 경계)
#       검정 막대  = 극단값 (이 경계모수의 |오차| ≥ EXTREME_CUT)
#       진회색 막대 = 함께 제외 (EXTREME_UNIT = "rep": 다른 경계모수가 극단값이라 반복째 빠진 값)
#       옅은 막대  = 남는 값
#       점선 = 극단값 제외 후 추정치 평균
#
# x축 (00_config.R 의 HIST_X_SCALE)
#   "auto"      : 극단값이 있는 경계모수만 pseudo_log, 없으면 linear (기본)
#   "pseudo_log": 0 근처는 거의 선형, 멀어질수록 로그 — 극단값(수십~수천)과 몰려 있는 값을 한 그림에
#   "linear"    : 보통 눈금 (극단값이 크면 몰려 있는 값이 막대 하나로 보임)
#   x축 범위 = 그 경계모수 추정치 전체 범위 (세 채점함수 간격 그림 공통, 두 판 공통).
#   잘리는 경계(진모수 ± EXTREME_CUT)가 범위 밖이면 그 패널에는 경계선 대신 "경계 ±… 범위 밖" 이라고 적음
#
# 출력: R_thesis/output/figures/nrm_histograms/
# =============================================================================

source("R_thesis/00_functions.R", encoding = "UTF-8")
if (!exists("HIST_X_SCALE")) HIST_X_SCALE <- "auto"
if (!exists("HIST_BINS"))    HIST_BINS <- 40
message("[06] NRM 경계모수 추정치 히스토그램")
SUB <- "nrm_histograms"

if (!file.exists(file.path(DATA_DIR, "nrm_item1.rds"))) {
  message("  NRM 자료 없음 → 건너뜀")
} else {

nrm <- nrm_flags(prepare_reps(readRDS(file.path(DATA_DIR, "nrm_item1.rds"))))

ST_LAB  <- c(keep = "남는 값", along = "함께 제외(반복 단위)", ext = "극단값")
ST_FILL <- setNames(c("grey80", "grey45", "black"), ST_LAB)
LN_LAB  <- c(true = "진모수", mean = "추정치 평균", mean_keep = "평균(극단값 제외)")
LN_TYPE <- setNames(c("solid", "dashed", "dotted"), LN_LAB)

x_scale <- function(rng, mode) {
  if (mode == "pseudo_log") {
    br <- c(-10^(4:1), 0, 10^(1:4))
    br <- br[br >= rng[1] - 1e-9 & br <= rng[2] + 1e-9]
    scale_x_continuous(trans = scales::pseudo_log_trans(sigma = 1, base = 10), breaks = br,
                       labels = function(x) format(x, scientific = FALSE, trim = TRUE, drop0trailing = TRUE))
  } else scale_x_continuous(breaks = pretty(rng, n = 5))
}

hist_plot <- function(d, pm, sf_lab, rng, extreme, mode) {
  d <- d %>% mutate(est = .data[[pm]], true = .data[[paste0(pm, "_true")]],
                    is_ext = abs(.data[[paste0("err_", pm)]]) >= EXTREME_CUT,
                    status = ifelse(is_ext, "ext",
                                    ifelse(EXTREME_UNIT == "rep" & extreme_rep, "along", "keep")),
                    status = factor(ST_LAB[status], levels = ST_LAB))
  cells <- d %>% group_by(f_int, f_mean) %>%
    summarise(true = first(true), mean = mean(est), mean_keep = mean(est[status == ST_LAB[["keep"]]]),
              n_ext = sum(status == ST_LAB[["ext"]]), n_along = sum(status == ST_LAB[["along"]]), .groups = "drop")
  lines <- bind_rows(
    cells %>% transmute(f_int, f_mean, type = LN_LAB[["true"]], x = true),
    cells %>% transmute(f_int, f_mean, type = LN_LAB[["mean"]], x = mean),
    if (extreme) cells %>% transmute(f_int, f_mean, type = LN_LAB[["mean_keep"]], x = mean_keep)) %>%
    mutate(type = factor(type, levels = LN_LAB))
  cells <- cells %>% mutate(out = true - EXTREME_CUT < rng[1] & true + EXTREME_CUT > rng[2])
  brk <- if (mode == "pseudo_log") {
    tr <- scales::pseudo_log_trans(sigma = 1, base = 10)
    tr$inverse(seq(tr$transform(rng[1]), tr$transform(rng[2]), length.out = HIST_BINS + 1))
  } else seq(rng[1], rng[2], length.out = HIST_BINS + 1)

  p <- ggplot(d, aes(x = est))
  if (extreme) {
    p <- p +
      geom_rect(data = cells, aes(xmin = -Inf, xmax = true - EXTREME_CUT, ymin = -Inf, ymax = Inf),
                inherit.aes = FALSE, fill = "grey88") +
      geom_rect(data = cells, aes(xmin = true + EXTREME_CUT, xmax = Inf, ymin = -Inf, ymax = Inf),
                inherit.aes = FALSE, fill = "grey88") +
      geom_vline(data = cells, aes(xintercept = true - EXTREME_CUT), linetype = "dotdash", linewidth = 0.35) +
      geom_vline(data = cells, aes(xintercept = true + EXTREME_CUT), linetype = "dotdash", linewidth = 0.35) +
      geom_histogram(aes(fill = status), breaks = brk, colour = "black", linewidth = 0.15) +
      geom_rug(aes(colour = status), sides = "b", length = unit(0.03, "npc"), linewidth = 0.3) +
      scale_fill_manual(values = ST_FILL, name = NULL, drop = FALSE) +
      scale_colour_manual(values = ST_FILL, name = NULL, drop = FALSE) +
      geom_label(data = cells %>% mutate(lab = if (EXTREME_UNIT == "rep") sprintf("극단 %d / 함께 %d", n_ext, n_along)
                                               else sprintf("극단 %d", n_ext),
                                         lab = ifelse(out, paste0(lab, sprintf("\n경계 ±%g 범위 밖", EXTREME_CUT)), lab)),
                 aes(x = Inf, y = Inf, label = lab), inherit.aes = FALSE, hjust = 1, vjust = 1,
                 size = (FONT_PT - 3) / PT, family = FONT_FAMILY, fill = "white", label.size = 0,
                 label.padding = unit(1.5, "pt"))
  } else {
    p <- p + geom_histogram(breaks = brk, fill = "grey65", colour = "black", linewidth = 0.15) +
      geom_rug(sides = "b", length = unit(0.03, "npc"), linewidth = 0.3, colour = "grey20")
  }
  p + geom_vline(data = lines, aes(xintercept = x, linetype = type), linewidth = 0.6) +
    scale_linetype_manual(values = LN_TYPE, name = NULL) +
    x_scale(rng, mode) + coord_cartesian(xlim = rng) + scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    facet_3x3() +
    labs(x = sprintf("%s 추정치 (채점함수 간격 = %s)", pm, sf_lab), y = "빈도") + theme_thesis() +
    theme(legend.box = "vertical", legend.spacing.y = unit(0, "pt"),
          axis.text.x = element_text(size = FONT_PT - 3, angle = 45, hjust = 1)) +
    guides(linetype = guide_legend(order = 1, override.aes = list(linewidth = 0.6)),
           fill = guide_legend(order = 2), colour = "none")
}

made <- 0
for (pm in PARAMS) {
  rng <- range(nrm[[pm]])   # 경계모수마다 세 채점함수 간격 그림이 같은 x축
  mode <- if (HIST_X_SCALE == "auto") {
    if (any(abs(nrm[[paste0("err_", pm)]]) >= EXTREME_CUT)) "pseudo_log" else "linear"
  } else HIST_X_SCALE
  for (s in SF_LEVELS) {
    d <- nrm %>% filter(f_sf == s)
    if (!nrow(d)) next
    save_fig(hist_plot(d, pm, s, rng, FALSE, mode), SUB, sprintf("hist_%s_sf%s", pm, s), H_3X3 + 1.5)
    save_fig(hist_plot(d, pm, s, rng, TRUE, mode),  SUB, sprintf("hist_%s_sf%s_extreme", pm, s), H_3X3 + 2.5)
    made <- made + 2
  }
}
message(sprintf("  그림 %d개 → %s/%s/ (x축 설정: %s, 극단값 기준 |오차| ≥ %g, %s 단위)", made, FIG_DIR, SUB,
                HIST_X_SCALE, EXTREME_CUT, ifelse(EXTREME_UNIT == "rep", "반복", "경계모수 값")))
}
