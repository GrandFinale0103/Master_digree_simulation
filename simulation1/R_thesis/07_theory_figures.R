# =============================================================================
# 07_theory_figures.R  (simulation1/R_thesis)
# 이론 설명용 그림 9개 — 시뮬레이션 자료 없이 식으로 그림 (다른 그림과 같은 규칙: 폭 16 cm, 12pt,
# 한국어 라벨, 흑백 구분 = 명도·선 모양·점 모양)
#
#   fig0_2pl_gpcm_ccc.png      (a) 2PL 과 (b) GPCM 의 범주별 응답확률 (좌우로 나란히) — 곡선이 만나는 θ = 심각도 모수 / 경계모수
#   fig1b_gpcm_discrimination.png  변별도에 따른 GPCM 범주특성곡선의 퍼짐 (변별도 두 값, 좌우로 나란히)
#   fig1c_gpcm_reversed_b.png  경계모수 순서가 뒤바뀐 GPCM 문항 (b2 > b3 → 어느 θ 에서도 가장 높지 않은 범주가 생김)
#   fig1_gpcm_ccc.png          GPCM 범주특성곡선 (범주 4개, 경계모수 = 인접 범주 곡선이 만나는 θ)
#   fig2_nrm_ccc_example.png   NRM 범주특성곡선 예시 (Thissen, 1993 의 폭식증 문항)
#   fig3_bias_mechanism.png    채점함수 간격 불일치에 따른 GPCM 경계모수 추정 편향 기제 (2패널)
#   fig4a_intercept_error_b.png  같은 절편 모수 차이 오차라도 기울기 모수 차이가 작으면 경계모수가 크게 변함
#   fig4_sf_error_vs_b_error.png  채점함수 간격의 추정오차와 경계모수 추정오차의 관계
#   fig5_sf_reversal_b.png     추정된 채점함수 간격(감소·증가·전치)에 따른 경계모수 복원값의 변화
#
# 출력: R_thesis/output/figures/theory/
# 각 그림의 가정값은 아래 "설정" 에서 바꿀 수 있음
# =============================================================================

source("R_thesis/00_functions.R", encoding = "UTF-8")
message("[07] 이론 설명용 그림")
SUB <- "theory"

# ── 설정 ────────────────────────────────────────────────────────────────────
# 그림 0: (a) 2-모수 로지스틱 모형, (b) GPCM (그림 1 과 같은 모수)
F0_A <- 1.0                        # 2PL 변별도
F0_B <- 0.5                        # 2PL 심각도 모수
F0_LAB <- c("범주 0 (실패)", "범주 1 (정답)")
F0_TITLE <- c("(a) 2-모수 로지스틱 모형", "(b) 일반화부분점수모형(GPCM)")
F0_HEIGHT <- 10.5                  # 그림 높이 (cm). 폭은 16 cm 를 두 패널이 나눠 씀

# 그림 1b: 변별도만 다르고 경계모수는 그림 1 과 같음
F1B_A <- c(0.5, 2.0)               # 비교할 변별도 두 값 ((a) 왼쪽, (b) 오른쪽)
F1B_SHOW_B <- FALSE               # TRUE 면 경계모수 값(b1 = −1.2 …)을 패널 위에 적음
F1B_HEIGHT <- 9

# 그림 1c: 경계모수 순서가 뒤바뀐 문항 (b2 > b3)
F1C_A <- 1.0
F1C_B <- c(-1.2, 2.4, 1.0)
F1C_CAT_FIRST <- 1                 # 범주 번호 시작 (1 → 범주 1~4: 본문의 "범주 3" 이 어느 θ 에서도 가장 높지 않음)

# 그림 1: GPCM (범주 k = 0, 1, 2, 3)
F1_A <- 1.0                        # 기울기(변별도)
F1_B <- c(-1.2, 1.0, 2.4)          # 경계모수 b1, b2, b3
F1_THETA <- c(-4, 5)
F1_CAT_FIRST <- 1                  # GPCM 범주 번호 시작 (1 → 범주 1~4). 그림 0(a) 2PL 은 F0_LAB(범주 0, 1) 그대로

# 그림 2: NRM 예시 (Thissen, 1993) — P_k(θ) = exp(α_k θ + c_k) / Σ_h exp(α_h θ + c_h)
# 원문(Thissen, 1993)의 표 값 — 범주 A 기울기 0.93·절편 −0.82, …, E 기울기 −0.39·절편 2.02
F2_ALPHA <- c(A = 0.93,  B = -0.39, C = 0.24,  D = -0.39, E = -0.39)
F2_C     <- c(A = -0.82, B = 0.57,  C = -0.26, D = -1.49, E = 2.02)
F2_LAB   <- c(A = "(A) 집에서 혼자", B = "(B) 집에서 다른 사람들과 함께", C = "(C) 일반 음식점에서",
              D = "(D) 친구 집에서", E = "(E) 상관없음")
F2_THETA <- c(-3, 3)

# 그림 3: 인접범주 조건부 응답확률 = logistic(기울기 × (θ − b)) — 이론 설명용으로 가정한 값
F3 <- list(
  a = list(title = "(a) 범주 4와 5\n경계모수 4의 과소추정",
           true_slope = 0.33, gpcm_slope = 1.0, b = 2.5, b_shift = 1.3),
  b = list(title = "(b) 범주 3과 4\n경계모수 3의 과대추정",
           true_slope = 1.6,  gpcm_slope = 0.85, b = 1.5, b_shift = 2.0))
F3_THETA <- c(-3, 6)

# 그림 4a: 경계모수 = 절편 모수 차이 / 기울기 모수 차이
F4A_SLOPE <- c(0.2, 0.8)           # 기울기 모수 차이 (분모)
F4A_C     <- c(1.2, 1.4)           # 절편 모수 차이: 참값 → 추정오차(+0.2) 가 더해진 값
F4A_X <- c(1.0, 1.6); F4A_YLIM <- c(0, 8)

# 그림 4·5: 실제 경계모수, 공통 변별도
#   인접범주 로짓 = a Δs θ + Δc,  b = −Δc / (a Δs)  → 절편 오차가 없으면 b̂ = b Δs / Δŝ
F45_B <- 2
F4_SF <- c(1, 0.66, 0.33)          # 실제 채점함수 간격
F4_E  <- c(-0.3, 0.3)              # 채점함수 간격의 추정오차 범위
F4_YLIM <- c(-2, 10)
F5_SF <- 0.33                      # 실제 채점함수 간격
F5_E   <- 0.15                     # 간격 감소·증가 예: 실제 간격 ± 이 값 (0.18, 0.48)
F5_REV <- -0.15                    # 채점함수 전치 예 (추정된 채점함수 간격이 음수)
F5_X <- c(-0.65, 0.65); F5_YLIM <- c(-10, 10)

H_SINGLE <- 10.5                   # 그림 1·2·4·5 높이 (cm)
grid <- function(r, n = 801) seq(r[1], r[2], length.out = n)

# ── 그림 1: GPCM 범주특성곡선 ───────────────────────────────────────────────
gpcm_prob <- function(theta, a, b) {
  z <- matrix(sapply(0:length(b), function(k) if (k == 0) 0 * theta else a * k * theta - a * sum(b[seq_len(k)])),
              nrow = length(theta))
  e <- exp(z - apply(z, 1, max)); e / rowSums(e)
}
th <- grid(F1_THETA)
P1 <- gpcm_prob(th, F1_A, F1_B)
cat_lab1 <- paste("범주", F1_CAT_FIRST + 0:length(F1_B))   # 그림 0(b)·1·1b 공통
d1 <- data.frame(theta = rep(th, ncol(P1)), p = as.vector(P1),
                 cat = factor(rep(cat_lab1, each = length(th)), levels = cat_lab1))
cross1 <- data.frame(b = F1_B, p = sapply(seq_along(F1_B), function(k) gpcm_prob(F1_B[k], F1_A, F1_B)[1, k]),
                     lab = sprintf("b[%d] == '%s'", seq_along(F1_B),
                                   sub("-", "\u2212", formatC(F1_B, format = "f", digits = 1))))
p1 <- ggplot(d1, aes(theta, p, colour = cat, linetype = cat)) +
  geom_vline(data = cross1, aes(xintercept = b), colour = "grey50", linetype = "dashed", linewidth = 0.4) +
  geom_line(linewidth = 0.9) +
  geom_point(data = cross1, aes(b, p), inherit.aes = FALSE, size = 2.2) +
  geom_label(data = cross1, aes(x = b, y = 1.06, label = lab), inherit.aes = FALSE, parse = TRUE,
             size = (FONT_PT - 1) / PT, family = FONT_FAMILY, label.size = 0, fill = "white",
             label.padding = unit(1.5, "pt")) +
  scale_colour_manual(values = setNames(SERIES_STYLE$colour, cat_lab1), name = NULL) +
  scale_linetype_manual(values = setNames(SERIES_STYLE$linetype, cat_lab1), name = NULL) +
  scale_y_continuous(breaks = seq(0, 1, 0.25)) + scale_x_continuous(breaks = seq(F1_THETA[1], F1_THETA[2], 1)) +
  coord_cartesian(ylim = c(0, 1.1), xlim = F1_THETA, expand = FALSE) +
  labs(x = "θ", y = "응답 확률") + theme_thesis() +
  theme(panel.grid.major.x = element_blank(), plot.margin = margin(4, 12, 4, 4))
save_fig(p1, SUB, "fig1_gpcm_ccc", H_SINGLE)

# ── 그림 0: 2PL 과 GPCM — 인접 범주 곡선이 만나는 θ 가 심각도 모수 / 경계모수 ─────
#   2PL 은 범주가 2개인 GPCM 과 같으므로 gpcm_prob 를 그대로 씀
ccc_panel <- function(a, b, cat_lab, title, sym, legend_ncol, show_b = TRUE) {
  P <- gpcm_prob(th, a, b)
  d <- data.frame(theta = rep(th, ncol(P)), p = as.vector(P),
                  cat = factor(rep(cat_lab, each = length(th)), levels = cat_lab))
  lab <- if (length(b) == 1) sprintf("%s == '%s'", sym, sub("-", "\u2212", formatC(b, format = "f", digits = 1)))
         else sprintf("%s[%d] == '%s'", sym, seq_along(b), sub("-", "\u2212", formatC(b, format = "f", digits = 1)))
  # 패널 폭이 좁아 이웃 경계모수 글자가 겹치지 않도록 높이를 번갈아 둠
  cr <- data.frame(b = b, p = sapply(seq_along(b), function(k) gpcm_prob(b[k], a, b)[1, k]), lab = lab,
                   y = 1.07 + 0.12 * ((seq_along(b) - 1) %% 2))
  ggplot(d, aes(theta, p, colour = cat, linetype = cat)) +
    geom_vline(data = cr, aes(xintercept = b), colour = "grey50", linetype = "dashed", linewidth = 0.4) +
    geom_line(linewidth = 0.9) +
    geom_point(data = cr, aes(b, p), inherit.aes = FALSE, size = 2.2) +
    (if (show_b) geom_label(data = cr, aes(x = b, y = y, label = lab), inherit.aes = FALSE, parse = TRUE,
                            size = (FONT_PT - 1) / PT, family = FONT_FAMILY, label.size = 0, fill = "white",
                            label.padding = unit(1.5, "pt"))) +
    scale_colour_manual(values = setNames(SERIES_STYLE$colour[seq_along(cat_lab)], cat_lab), name = NULL) +
    scale_linetype_manual(values = setNames(SERIES_STYLE$linetype[seq_along(cat_lab)], cat_lab), name = NULL) +
    scale_y_continuous(breaks = seq(0, 1, 0.25)) + scale_x_continuous(breaks = seq(-4, 4, 2)) +
    coord_cartesian(ylim = c(0, if (show_b) 1.25 else 1.05), xlim = F1_THETA, expand = FALSE) +
    labs(title = title, x = "θ", y = "응답 확률") + theme_thesis() +
    theme(panel.grid.major.x = element_blank(), plot.margin = margin(4, 8, 4, 4),
          plot.title = element_text(size = FONT_PT, hjust = 0, margin = margin(0, 0, 4, 0))) +
    guides(colour = guide_legend(ncol = legend_ncol), linetype = guide_legend(ncol = legend_ncol))
}
th <- grid(F1_THETA)
p0 <- patchwork::wrap_plots(ccc_panel(F0_A, F0_B, F0_LAB, F0_TITLE[1], "b", 1),
                            ccc_panel(F1_A, F1_B, cat_lab1, F0_TITLE[2], "b", 2), nrow = 1)
save_fig(p0, SUB, "fig0_2pl_gpcm_ccc", F0_HEIGHT)

# ── 그림 1b: 변별도에 따른 범주특성곡선의 퍼짐 ─────────────────────────────
#   범주가 같으므로 범례 하나를 아래에 둠
p1b <- patchwork::wrap_plots(lapply(seq_along(F1B_A), function(i)
  ccc_panel(F1B_A[i], F1_B, cat_lab1, sprintf("(%s) 변별도 a = %s", letters[i], format(F1B_A[i], nsmall = 1)),
            "b", 4, show_b = F1B_SHOW_B)), nrow = 1, guides = "collect") & theme(legend.position = "bottom")
save_fig(p1b, SUB, "fig1b_gpcm_discrimination", F1B_HEIGHT)

# ── 그림 1c: 경계모수 순서가 뒤바뀐 문항 ────────────────────────────────────
#   b_k = 범주 k−1 과 k 곡선이 만나는 θ (순서가 뒤바뀌어도 성립). 그림 1 과 같은 꾸밈
th <- grid(F1_THETA)
P1c <- gpcm_prob(th, F1C_A, F1C_B)
cat_lab1c <- paste("범주", F1C_CAT_FIRST + 0:length(F1C_B))
d1c <- data.frame(theta = rep(th, ncol(P1c)), p = as.vector(P1c),
                  cat = factor(rep(cat_lab1c, each = length(th)), levels = cat_lab1c))
cross1c <- data.frame(b = F1C_B,
                      p = sapply(seq_along(F1C_B), function(k) gpcm_prob(F1C_B[k], F1C_A, F1C_B)[1, k]),
                      lab = sprintf("b[%d] == '%s'", seq_along(F1C_B),
                                    sub("-", "\u2212", formatC(F1C_B, format = "f", digits = 1))))
p1c <- ggplot(d1c, aes(theta, p, colour = cat, linetype = cat)) +
  geom_vline(data = cross1c, aes(xintercept = b), colour = "grey50", linetype = "dashed", linewidth = 0.4) +
  geom_line(linewidth = 0.9) +
  geom_point(data = cross1c, aes(b, p), inherit.aes = FALSE, size = 2.2) +
  geom_label(data = cross1c, aes(x = b, y = 1.06, label = lab), inherit.aes = FALSE, parse = TRUE,
             size = (FONT_PT - 1) / PT, family = FONT_FAMILY, label.size = 0, fill = "white",
             label.padding = unit(1.5, "pt")) +
  scale_colour_manual(values = setNames(SERIES_STYLE$colour, cat_lab1c), name = NULL) +
  scale_linetype_manual(values = setNames(SERIES_STYLE$linetype, cat_lab1c), name = NULL) +
  scale_y_continuous(breaks = seq(0, 1, 0.25)) + scale_x_continuous(breaks = seq(F1_THETA[1], F1_THETA[2], 1)) +
  coord_cartesian(ylim = c(0, 1.1), xlim = F1_THETA, expand = FALSE) +
  labs(x = "θ", y = "응답 확률") + theme_thesis() +
  theme(panel.grid.major.x = element_blank(), plot.margin = margin(4, 12, 4, 4))
save_fig(p1c, SUB, "fig1c_gpcm_reversed_b", H_SINGLE)
# 확인: 어느 θ 에서도 가장 높지 않은 범주
never <- setdiff(cat_lab1c, cat_lab1c[unique(apply(P1c, 1, which.max))])
message("  그림 1c: 어느 θ 에서도 응답 확률이 가장 높지 않은 범주 = ", paste(never, collapse = ", "))

# ── 그림 2: NRM 범주특성곡선 예시 ───────────────────────────────────────────
th <- grid(F2_THETA)
z2 <- outer(th, F2_ALPHA) + matrix(F2_C, length(th), length(F2_C), byrow = TRUE)
P2 <- exp(z2 - apply(z2, 1, max)); P2 <- P2 / rowSums(P2)
lev2 <- unname(F2_LAB)
d2 <- data.frame(theta = rep(th, ncol(P2)), p = as.vector(P2),
                 cat = factor(rep(lev2, each = length(th)), levels = lev2))
st2 <- data.frame(colour = c("black", "grey40", "grey62", "black", "grey40"),
                  linetype = c("solid", "dashed", "dotted", "dotdash", "longdash"))
# 곡선 옆 글자(A~E) 위치: θ, 곡선에서 위로 띄울 거리, 가로 정렬 (모수를 바꾸면 여기도 맞춰 조정)
F2_TAG <- data.frame(lab = c("A", "B", "C", "D", "E"), theta = c(2.55, -2.5, 2.4, 1.2, -2.5),
                     dy = c(0, 0.04, 0.035, 0.03, 0.04), hjust = c(1.6, 0.5, 0.5, 0.5, 0.5))
lab2 <- F2_TAG %>% mutate(p = sapply(seq_len(n()), function(i)
  approx(th, P2[, match(lab[i], names(F2_LAB))], theta[i])$y) + dy)
p2 <- ggplot(d2, aes(theta, p, colour = cat, linetype = cat)) +
  geom_line(linewidth = 0.9) +
  geom_text(data = lab2, aes(theta, p, label = lab, hjust = hjust), inherit.aes = FALSE, vjust = 0,
            size = FONT_PT / PT, family = FONT_FAMILY) +
  scale_colour_manual(values = setNames(st2$colour, lev2), name = NULL) +
  scale_linetype_manual(values = setNames(st2$linetype, lev2), name = NULL) +
  scale_y_continuous(breaks = seq(0, 1, 0.2)) +
  coord_cartesian(ylim = c(0, 1), xlim = F2_THETA, expand = FALSE) +
  labs(x = "θ", y = "응답 확률") + theme_thesis() + theme(plot.margin = margin(4, 12, 4, 4)) +
  guides(colour = guide_legend(ncol = 2), linetype = guide_legend(ncol = 2))
save_fig(p2, SUB, "fig2_nrm_ccc_example", H_SINGLE + 2)

# ── 그림 3: 채점함수 간격 불일치에 따른 GPCM 경계모수 추정 편향 기제 ────────
F3_SERIES <- c("실제 모형", "GPCM", "경계모수 이동 후")
th <- grid(F3_THETA)
DENS_TOP <- -0.06; DENS_H <- 0.22          # 사람모수 분포를 그릴 자리 (0 아래)
d3 <- bind_rows(lapply(F3, function(f) bind_rows(
  data.frame(theta = th, p = plogis(f$true_slope * (th - f$b)), series = F3_SERIES[1]),
  data.frame(theta = th, p = plogis(f$gpcm_slope * (th - f$b)), series = F3_SERIES[2]),
  data.frame(theta = th, p = plogis(f$gpcm_slope * (th - f$b_shift)), series = F3_SERIES[3])) %>%
  mutate(panel = f$title))) %>%
  mutate(series = factor(series, levels = F3_SERIES), panel = factor(panel, levels = sapply(F3, `[[`, "title")))
info3 <- bind_rows(lapply(F3, function(f) data.frame(panel = f$title, b = f$b, b_shift = f$b_shift))) %>%
  mutate(panel = factor(panel, levels = levels(d3$panel)))
dens3 <- bind_rows(lapply(F3, function(f) data.frame(panel = f$title, theta = th,
                                                     ymin = DENS_TOP - DENS_H,
                                                     ymax = DENS_TOP - DENS_H + DENS_H * dnorm(th) / dnorm(0)))) %>%
  mutate(panel = factor(panel, levels = levels(d3$panel)))
p3 <- ggplot(d3, aes(theta, p)) +
  geom_ribbon(data = dens3, aes(x = theta, ymin = ymin, ymax = ymax), inherit.aes = FALSE, fill = "grey82") +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
  geom_vline(data = info3, aes(xintercept = b), colour = "grey50", linetype = "dashed", linewidth = 0.4) +
  geom_line(aes(colour = series, linetype = series, linewidth = series)) +
  geom_segment(data = info3, aes(x = b, xend = b_shift, y = 0.5, yend = 0.5), inherit.aes = FALSE,
               arrow = arrow(length = unit(2.2, "mm"), type = "closed"), linewidth = 0.6) +
  scale_colour_manual(values = setNames(c("black", "grey45", "black"), F3_SERIES), name = NULL) +
  scale_linetype_manual(values = setNames(c("solid", "dashed", "dotted"), F3_SERIES), name = NULL) +
  scale_linewidth_manual(values = setNames(c(1.0, 0.9, 1.0), F3_SERIES), name = NULL) +
  scale_y_continuous(breaks = seq(0, 1, 0.25)) + scale_x_continuous(breaks = seq(-3, 6, 3)) +
  coord_cartesian(ylim = c(DENS_TOP - DENS_H, 1.02), xlim = F3_THETA, expand = FALSE) +
  facet_wrap(~ panel, nrow = 1) +
  labs(x = "θ", y = "조건부 응답확률") + theme_thesis() +
  theme(panel.grid.major.x = element_blank(), panel.spacing = unit(5, "mm"),
        strip.text = element_text(size = FONT_PT, lineheight = 1.1))
save_fig(p3, SUB, "fig3_bias_mechanism", 11)

# ── 그림 4a: 절편 모수 차이의 오차가 경계모수에 미치는 영향 ─────────────────
lev4a <- paste("기울기 모수 차이 =", format(F4A_SLOPE))
st4a <- setNames(c("black", "grey45"), lev4a); lt4a <- setNames(c("solid", "dashed"), lev4a)
xx <- grid(F4A_X)
d4a <- bind_rows(lapply(seq_along(F4A_SLOPE), function(i)
  data.frame(x = xx, b = xx / F4A_SLOPE[i], s = lev4a[i]))) %>% mutate(s = factor(s, levels = lev4a))
pt4a <- expand.grid(i = seq_along(F4A_SLOPE), j = 1:2) %>%
  mutate(s = factor(lev4a[i], levels = lev4a), x = F4A_C[j], b = x / F4A_SLOPE[i],
         kind = c("참값", "추정치")[j],
         lab = format(round(b, 2), nsmall = 1, drop0trailing = TRUE, trim = TRUE))
chg4a <- pt4a %>% group_by(s) %>% summarise(lo = min(b), hi = max(b), .groups = "drop") %>%
  mutate(d = hi - lo, lab = paste0("+", format(round(d, 2), nsmall = 1, drop0trailing = TRUE, trim = TRUE)))
XB <- F4A_C[2] + 0.06                                   # 변화량 화살표의 x 위치
p4a <- ggplot(d4a, aes(x, b)) +
  annotate("rect", xmin = F4A_C[1], xmax = F4A_C[2], ymin = -Inf, ymax = Inf, fill = "grey92") +
  annotate("text", x = mean(F4A_C), y = F4A_YLIM[2], vjust = 1.4, size = (FONT_PT - 1) / PT,
           family = FONT_FAMILY, label = sprintf("절편 모수 차이
%s → %s", F4A_C[1], F4A_C[2]), lineheight = 0.95) +
  # 점에서 화살표까지 가로 안내선
  geom_segment(data = pt4a, aes(x = x, xend = XB, y = b, yend = b), colour = "grey55", linetype = "dotted",
               linewidth = 0.4) +
  geom_line(aes(colour = s, linetype = s), linewidth = 0.9) +
  geom_point(data = pt4a, aes(x, b, shape = kind), size = 2.6, fill = "white", stroke = 0.9) +
  geom_text(data = pt4a, aes(x, b, label = lab), hjust = 1.35, vjust = -0.5, size = (FONT_PT - 1) / PT,
            family = FONT_FAMILY) +
  geom_segment(data = chg4a, aes(x = XB, xend = XB, y = lo, yend = hi), inherit.aes = FALSE,
               arrow = arrow(length = unit(1.6, "mm"), type = "closed"), linewidth = 0.6) +
  geom_label(data = chg4a, aes(x = XB, y = (lo + hi) / 2, label = lab), inherit.aes = FALSE, hjust = -0.15,
             size = FONT_PT / PT, family = FONT_FAMILY, label.size = 0, fill = "white",
             label.padding = unit(1.5, "pt")) +
  scale_colour_manual(values = st4a, name = NULL) + scale_linetype_manual(values = lt4a, name = NULL) +
  scale_shape_manual(values = c("참값" = 16, "추정치" = 21), name = NULL) +
  scale_x_continuous(breaks = seq(F4A_X[1], F4A_X[2], 0.1)) + scale_y_continuous(breaks = seq(0, F4A_YLIM[2], 1)) +
  coord_cartesian(xlim = F4A_X, ylim = F4A_YLIM, expand = FALSE) +
  labs(x = "절편 모수 차이", y = "경계모수") + theme_thesis() +
  theme(panel.grid.minor = element_blank(), plot.margin = margin(6, 12, 4, 4), legend.box = "vertical",
        legend.spacing.y = unit(0, "pt")) +
  guides(colour = guide_legend(order = 1), linetype = guide_legend(order = 1), shape = guide_legend(order = 2))
save_fig(p4a, SUB, "fig4a_intercept_error_b", H_SINGLE + 0.5)

# ── 그림 4: 채점함수 간격의 추정오차와 경계모수 추정오차 ────────────────────
#   b̂ − b = b Δs / (Δs + e) − b = −b e / (Δs + e)
e <- grid(F4_E, 2001)
lev4 <- c("1", "0.66", "0.33")   # 범례 제목 = 채점함수 간격
d4 <- bind_rows(lapply(seq_along(F4_SF), function(i)
  data.frame(e = e, err = -F45_B * e / (F4_SF[i] + e), series = lev4[i]))) %>%
  mutate(series = factor(series, levels = lev4))
p4 <- ggplot(d4, aes(e, err, colour = series, linetype = series)) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = "grey50", linetype = "dashed", linewidth = 0.4) +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(values = setNames(c("grey62", "grey40", "black"), lev4), name = LAB$sf) +
  scale_linetype_manual(values = setNames(c("solid", "dashed", "dotdash"), lev4), name = LAB$sf) +
  scale_x_continuous(breaks = seq(-0.3, 0.3, 0.1), labels = function(x) sprintf("%.1f", x)) +
  scale_y_continuous(breaks = seq(F4_YLIM[1], F4_YLIM[2], 2)) +
  coord_cartesian(xlim = F4_E, ylim = F4_YLIM, expand = FALSE) +
  labs(x = "채점함수 간격의 추정오차", y = "경계모수의 추정오차") + theme_thesis() +
  theme(plot.margin = margin(8, 16, 4, 4))
save_fig(p4, SUB, "fig4_sf_error_vs_b_error", H_SINGLE)

# ── 그림 5: 채점함수 간격의 추정값에 따른 경계모수 복원값 ─────────────────────
#   b̂ = b Δs / Δŝ  (절편 오차 없음)
#   같은 크기(F5_E)로 간격이 줄면(과소추정) 경계모수가 크게 늘고, 늘면(과대추정) 조금 줄며,
#   간격이 음수(채점함수 전치)면 경계모수도 음수
REG5 <- c(rev = "채점함수 전치", dec = "간격 감소", inc = "간격 증가")
x5 <- grid(F5_X, 4001); x5 <- x5[abs(x5) > 1e-3]
d5 <- data.frame(x = x5, b = F45_B * F5_SF / x5) %>% mutate(seg = ifelse(x < 0, "neg", "pos"))
f5 <- function(x) F45_B * F5_SF / x
fmt5 <- function(v, sign = FALSE) sub("-", "\u2212", paste0(if (sign && v > 0) "+" else "", formatC(v, format = "f", digits = 2)))
pts5 <- data.frame(kind = c("true", "dec", "inc", "rev"),
                   x = c(F5_SF, F5_SF - F5_E, F5_SF + F5_E, F5_REV)) %>%
  mutate(b = f5(x), br = round(b + 1e-9, 2), shape = 16,   # 점은 모두 검정 채운 점. 글자: 소수 둘째 자리, 변화량 = 반올림한 값 − 진모수
         lab = c(sprintf("진모수 = %g", F45_B),
                 sprintf("%s (%s)", fmt5(br[2]), fmt5(br[2] - F45_B, TRUE)),
                 sprintf("%s (%s)", fmt5(br[3]), fmt5(br[3] - F45_B, TRUE)),
                 sprintf("%s (%s)", fmt5(br[4]), fmt5(br[4] - F45_B, TRUE))),
         hjust = c(-0.12, -0.12, 0.5, 1.12), vjust = c(-0.6, -0.2, 1.7, 0.5))
# 진모수(점선)에서 추정치까지 화살표 — 화살촉이 점에 가리지 않도록 점 앞에서 멈춤
arr5 <- pts5 %>% filter(kind != "true") %>% mutate(yend = b - sign(b - F45_B) * 0.3)
p5 <- ggplot(d5, aes(x, b)) +
  annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = Inf, fill = "grey90") +
  annotate("rect", xmin = 0, xmax = F5_SF, ymin = -Inf, ymax = Inf, fill = "grey97") +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.4) +
  geom_hline(yintercept = F45_B, colour = "grey50", linetype = "dotted", linewidth = 0.5) +
  geom_vline(xintercept = 0, colour = "grey30", linetype = "dashed", linewidth = 0.4) +
  geom_vline(xintercept = F5_SF, colour = "grey50", linetype = "dotted", linewidth = 0.5) +
  geom_line(aes(linetype = seg, group = seg), linewidth = 0.9) +
  geom_segment(data = arr5, aes(x = x, xend = x, y = F45_B, yend = yend), colour = "grey35", linewidth = 0.5,
               arrow = arrow(length = unit(1.6, "mm"), type = "closed")) +
  geom_point(data = pts5, aes(shape = I(shape)), size = 2.8, fill = "white", stroke = 0.9) +
  geom_label(data = pts5, aes(label = lab, hjust = hjust, vjust = vjust), size = (FONT_PT - 1) / PT,
             family = FONT_FAMILY, label.size = 0, fill = NA, label.padding = unit(1, "pt")) +
  annotate("text", x = c(F5_X[1] / 2, F5_SF / 2, (F5_SF + F5_X[2]) / 2), y = F5_YLIM[2], vjust = 1.5,
           label = unname(REG5), size = (FONT_PT - 1) / PT, family = FONT_FAMILY) +
  scale_linetype_manual(values = c(neg = "dashed", pos = "solid"), guide = "none") +
  annotate("text", x = F5_SF, y = F5_YLIM[1], hjust = -0.08, vjust = -0.4, lineheight = 0.95,
           label = sprintf("실제 간격\n= %g", F5_SF), size = (FONT_PT - 1) / PT, family = FONT_FAMILY) +
  scale_x_continuous(breaks = seq(-0.6, 0.6, 0.2), labels = function(x) sub("-", "\u2212", sprintf("%.1f", x))) +
  scale_y_continuous(breaks = seq(F5_YLIM[1], F5_YLIM[2], 2),
                     labels = function(x) sub("-", "\u2212", x)) +
  coord_cartesian(xlim = F5_X, ylim = F5_YLIM, expand = FALSE) +
  labs(x = "추정된 채점함수 간격", y = "복원된 경계모수") + theme_thesis() +
  theme(panel.grid.minor = element_blank(), plot.margin = margin(8, 12, 4, 4))
save_fig(p5, SUB, "fig5_sf_reversal_b", H_SINGLE + 1)
message(sprintf("  그림 5: 진모수 %g, 실제 간격 %g → 간격 %s: %s", F45_B, F5_SF,
                paste(formatC(pts5$x, format = "f", digits = 2), collapse = ", "),
                paste(formatC(pts5$b, format = "f", digits = 3), collapse = ", ")))

message(sprintf("  그림 9개 → %s/%s/", FIG_DIR, SUB))
