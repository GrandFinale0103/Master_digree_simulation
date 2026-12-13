# R_thesis: 학위논문 결과 분석 (simulation1, 정규분포 27개 조건)

연구 가설 검증 절차대로 분산분석·후속분석을 하고, 논문에 넣을 표(CSV)와 그림(PNG)을 만듭니다.

## 실행

```r
setwd("경로/simulation1")
source("R_thesis/run_all.R", encoding = "UTF-8")
```

먼저 필요한 것: GPCM 추정(`R/06_main.R`), NRM 추정(`R/15_nrm_estimation.R`).
설정만 바꿔 다시 분석할 때는 `run_all.R` 의 `COLLECT <- FALSE` 로 결과 파일 읽기를 건너뜁니다.
필요한 패키지: dplyr, tidyr, ggplot2, scales, ragg (없으면 자동 설치), data.table (있으면 빠름)

| 스크립트 | 내용 |
|---|---|
| `01_collect_data.R` | 정규분포 27개 조건의 문항 1 GPCM·NRM 추정값을 모음 |
| `02_gpcm.R` | GPCM 전치 비율, b1~b4 Bias·RMSE — 3원 분산분석과 후속분석 |
| `03_nrm_transposition.R` | 전치 비율 GPCM vs NRM — 사원혼합분산분석, 채점함수 전치로 인한 전치 비율 |
| `04_nrm_error.R` | NRM b1~b4 Bias·RMSE — 전체 / 극단값 제외 / 채점함수 전치 제외 각각 3원 분산분석과 후속분석 |
| `05_transposition_logit.R` | 전치 발생 비율 로지스틱 회귀 — GPCM 3원, NRM 3원, NRM 채점함수 전치로 인한 전치 3원, GPCM vs NRM GEE |

## 분석 방법

**분산분석:** 채점함수 간격(3) × 경계모수 간격(3) × 문항 심각도(3), 반복(조건당 약 1000개) 단위 자료
- 종속변인: 전치 = 전치 여부 0/1 (셀 평균 = 전치 비율), Bias = b̂ − b, RMSE = (b̂ − b)² (셀 평균 = MSE, √ = RMSE; `RMSE_DV`)
- Type III (가중하지 않은 주변평균 비교). 반복 수가 조건마다 달라도 `car::Anova(type = 3)` 와 같은 값 (검증함)
- 효과크기: η², 편η²

**후속분석** (채점함수 간격 중심, `00_functions.R` 3절)

| 유의한 효과 | 후속분석 |
|---|---|
| 삼원상호작용 | 단순주효과: 경계모수 간격 × 문항 심각도 9개 조합마다 채점함수 간격의 효과 + 쌍별 비교 |
| | 단순상호작용: 문항 심각도 수준마다 채점함수 × 경계모수 간격, 경계모수 간격 수준마다 채점함수 × 문항 심각도 |
| | 단순대비: 단순상호작용 그림의 패널마다, 채점함수 간격 수준별로 경계모수 간격(또는 문항 심각도) 수준끼리 쌍별 비교 (교정 묶음 = 같은 패널·같은 채점함수 간격의 3쌍) |
| 채점함수 포함 이원상호작용만 | 상대 변인 수준마다 채점함수 간격의 단순주효과 + 쌍별 비교 |
| 채점함수 주효과만 | 채점함수 간격 사후검정 (쌍별 비교) |

- **9개 조건 단순주효과 항상 진행** (`ALWAYS_CELL_SME = TRUE`): GPCM vs NRM 비교를 뺀 모든 3원 분석에서
  삼원상호작용이 유의하지 않아도 경계모수 간격 × 문항 심각도 9개 조건마다 채점함수 간격의 단순주효과와 쌍별 비교(문자 a, b, c)를 진행
  → `simple_main_effects_9cells.csv`, `pairwise_9cells.csv`, `simple_main_effects_3x3.png`
  (삼원상호작용이 유의하면 같은 내용이 `simple_main_effects.csv`, `pairwise.csv` 에 있음)
- 오차항: 전체 모형의 MSE (pooled error)
- 다중비교 교정: Dunn(Bonferroni) — 단순주효과 묶음(9개 또는 3개), 쌍별 비교는 한 조건 안의 3쌍 (`P_ADJUST` 로 "holm" 가능)
- 그림의 문자(a, b, c): 같은 문자를 공유하는 채점함수 간격끼리는 교정 후 차이가 유의하지 않음
- 반복 수가 많아 작은 효과도 유의하므로, 효과크기 기준을 두려면 `MIN_PETA2` (예: 0.01)

**사원혼합분산분석 (전치 비율, GPCM vs NRM)**
- 같은 응답 자료를 두 모형으로 추정 → 반복을 개체, 추정 모형을 개체내 요인(2수준)으로 둠 (두 모형 모두 분석 가능한 반복만)
- 개체내 요인이 2수준이므로 두 모형 평균의 분산분석(개체간 효과)과 차이(NRM − GPCM)의 분산분석(모형이 들어간 효과)으로 계산
  — `aov(... + Error(개체/모형))` 와 F·SS 가 같음 (검증함)
- 후속분석: 모형이 들어간 유의한 효과 중 최고차 효과마다, 그 효과의 다른 변인 수준 조합별로 모형 차이 검정 (교정 포함)
- 채점함수 전치로 인한 전치: NRM 전치 반복 중 추정 채점함수에 ak_k − ak_{k−1} ≤ 0 이 있는 비율 (`SF_REV_POSITIONS`)

**NRM Bias·RMSE 반복 집합**

| 집합 | 제외 |
|---|---|
| NRM(전체) | 없음 (수렴하고 b1~b4 가 계산된 반복 전체) |
| NRM(극단값 제외) | \|b̂_k − b_k\| ≥ 10 (`EXTREME_CUT`). 기본은 b1~b4 중 하나라도 해당하면 반복 전체 제외 (`EXTREME_UNIT = "param"` 이면 그 경계모수 값만) |
| NRM(채점함수 전치 제외) | 추정 채점함수에 전치가 있는 반복만 제외 |

**로지스틱 회귀 (전치 발생 비율만, `05_transposition_logit.R`)**
- 3원 로지스틱 회귀 세 가지 (같은 절차·같은 표·같은 그림)
  1. GPCM 전치 (`gpcm_transposition_logit`)
  2. NRM 전치, NRM 만 (`nrm_only_transposition_logit`)
  3. NRM 채점함수 전치로 인한 경계모수 전치 (`nrm_sfrev_transposition_logit`) — 종속변인 `SFREV_DENOM`:
     `"all"` = 전체 반복 중 경계모수 전치 + 채점함수 전치가 함께 일어난 비율 (기본), `"transposed"` = 전치 반복 중 채점함수 전치 비율
- 전체 효과크기: 전체 모형 vs 영모형 LR χ²(26), McFadden·Cox–Snell·Nagelkerke R² (`model_fit.csv`, `logistic.csv` 마지막 행)
  GEE 는 모든 효과 Wald χ²(53) 과, 두 모형 응답을 독립으로 본 이항 우도로 계산한 의사 R² (기술 지표)
- GPCM 전치: 3원 로지스틱 회귀, 효과 검정 = 우도비(LR) χ² (Type III, 로짓 척도의 가중하지 않은 주변평균)
  — `car::Anova(glm, type = 3, test = "LR")` 합-0 대비와 같음 (검증함). 효과크기: 의사 R² = LR χ² / 영모형 이탈도
- GPCM vs NRM 전치: 같은 반복의 짝 자료 → 반복을 군집으로 둔 GEE 로지스틱 (로버스트 공분산), Wald χ²
  — `geepack::geeglm` 과 같음 (검증함). 개체간 효과 = 두 모형 로짓 평균, 모형 효과 = 로짓 차이(log 승산비)
- 후속분석: GPCM 과 GEE 는 분산분석에서 진행한 단순주효과·단순상호작용·쌍별 비교·모형 차이 단순주효과를 **같은 검정으로** 로지스틱으로 다시 함
  (`LOGIT_FOLLOWUP = "anova"`, 기본). `"own"` 이면 로지스틱 결과의 유의성으로 따로 정함.
  NRM 만의 두 분석(2·3)은 대응하는 분산분석이 없어 로지스틱 결과로 정함
  쌍별 비교와 모형 차이는 승산비(OR)와 95% 신뢰구간도 제시
- 셀 보정 `LOGIT_CC = 0.5`: 모든 셀의 전치 수에 0.5, 반복 수에 1 을 더함 (Haldane–Anscombe 보정)
  전치 0% 셀이 있으면 로짓이 무한대가 되어 검정이 계산되지 않는 분리 문제를 막음 (포화 모형에서 Firth 벌점 최대우도와 같음)
- `anova_vs_logit.csv`: 효과마다 분산분석과 로지스틱의 유의성 판정 비교
  (두 방법은 척도가 달라 — 확률 vs 로짓 — 상호작용의 결론이 다를 수 있음)
- 그림: 02·03번과 같은 배치. 값은 로짓 추정값을 비율로 되돌린 값 ±95% CI, 패널 표기는 χ²

## 출력 (`R_thesis/output/`)

- `summary_gpcm.txt`, `summary_nrm_transposition.txt`, `summary_nrm_error.txt` — 분석마다 삼원상호작용 결과와 진행한 후속분석
- `tables/anova_overview_*.csv` — 모든 분석의 분산분석 결과를 한 표에 (취사선택용)
- 분석마다 폴더 하나 (`tables/<분석>/`, `figures/<분석>/`)
  - `gpcm_transposition`, `gpcm_bias_b1` ~ `gpcm_rmse_b4`
  - `nrm_transposition` (혼합분산분석, 모형 비교, 채점함수 전치 비율)
  - `nrm_all_*`, `nrm_excl_extreme_*`, `nrm_excl_sfrev_*` (Bias·RMSE × b1~b4)
  - `nrm_exclusions` (조건별 제외 반복 수·비율), `compare_error` (GPCM 과 NRM 세 집합 비교 그림)
  - `gpcm_transposition_logit`, `nrm_transposition_logit` (로지스틱 회귀 버전, `summary_transposition_logit.txt`)

| 표 | 내용 |
|---|---|
| `descriptive.csv` | 조건별 반복 수와 값 (전치 비율 %, Bias, RMSE) |
| `anova.csv` | 3원 분산분석 표 (SS, df, MS, F, p, η², 편η²) |
| `simple_main_effects.csv` | 단순주효과 (F, p, 교정 p) |
| `simple_interactions.csv` | 단순상호작용 (삼원상호작용 유의 시) |
| `simple_contrasts.csv` | 단순대비 (삼원상호작용 유의 시): 분산분석 = 평균 차이·t, 로지스틱 = 승산비·LR χ², 해당 단순상호작용의 유의 여부도 함께 |
| `pairwise.csv` | 채점함수 간격 쌍별 비교 (평균 차이는 분석 척도: 전치 %p, Bias, RMSE 는 제곱오차) |
| `nrm_exclusions/extreme_list.csv` | 극단값으로 잘려 나간 반복 하나하나: 조건, 반복 번호, 극단값 경계모수, b1~b4 참값·추정값·오차, 기울기·추정 채점함수(ak1~ak3), 채점함수·경계모수 전치 여부 |
| `nrm_exclusions/extreme_summary.csv` | 조건 × 경계모수별 극단값 수·비율, 과대(+)/과소(−) 수, 극단 오차 최솟값·중앙값·최댓값, 함께 제외된 비극단값 수, \|오차\| 크기 구간별 개수 |
| `nrm_exclusions/extreme_summary_overall.csv` | 위 집계를 경계모수별 전체로 (마지막 행 = 반복 단위) |
| `mixed_anova.csv`, `simple_effects_model.csv`, `sf_reversal.csv` | 사원혼합분산분석, 모형 차이 단순주효과, 채점함수 전치 비율 |

| 그림 | 내용 |
|---|---|
| `descriptive_3x3.png` | 조건별 값 (전치 비율 = 막대, 0~100%: GPCM·NRM·채점함수 전치 로지스틱 폴더 모두 같은 형식, Bias·RMSE = 꺾은선) |
| `simple_main_effects_3x3.png` | 9개 조건 단순주효과 (기술 그림을 대신함): 조건별 추정값 ±95% CI, 패널마다 단순주효과 F 또는 χ²(교정 후 유의 표시), 문자 = 쌍별 비교. 전치 비율(GPCM·NRM·채점함수 전치 로지스틱 모두)은 막대(기술 그림과 같은 모양), y축 눈금 항상 0~100. Bias·RMSE 는 꺾은선 |
| `simple_interaction_sf_x_int_by_mean.png` 등 | 단순상호작용 그림 (패널의 F = 단순상호작용 검정) |
| `simple_contrasts_int_by_mean.png`, `simple_contrasts_mean_by_int.png` | 단순대비 그림 (꺾은선): x = 대비하는 변인(경계모수 간격 / 문항 심각도), 행 = 채점함수 간격, 열 = 단순상호작용 패널 변인. 패널 하나 = 대비 묶음 하나라 점 위 문자(a, b, c)는 그 패널의 세 점끼리 비교 (같은 문자 = 교정 후 차이 없음). 열 제목 = 그 열의 단순상호작용 F(또는 χ²), 유의 표시는 위첨자 |
| `posthoc_main_effects.png` (`nrm_sfrev_transposition_logit/` 만) | 채점함수 전치로 인한 전치 로지스틱: 세 주효과 사후분석 1×3 (채점함수 간격·경계모수 간격·문항 심각도), 로짓 주변평균 비율 ±95% CI, 문자 a·b·c = 요인 안 쌍별 비교(교정 후), 왼쪽 위 = 주효과 LR χ². 표 = `posthoc_main_effects.csv` (쌍별 승산비·LR χ², 요인마다 따로 교정) |
| `simple_main_effects_by_*.png`, `posthoc_sf.png` | 이원상호작용만 / 주효과만 유의할 때 |
| `difference_3x3.png` | 전치 비율 차이 NRM − GPCM: 0 위 = NRM 이 더 높음(짙은 회색), 아래 = GPCM 이 더 높음(흰색) |
| `nrm_sf_reversal_3x3.png` | NRM 전치 비율 (짙은 회색 = 채점함수 전치 동반, 옅은 회색 = 없음), 막대 위 숫자 = 전치 중 채점함수 전치 비중 |
| `simple_effects_model_x_*.png` | 모형 차이 단순주효과: 차이 막대(0 기준, 위 = NRM, 아래 = GPCM), 별표 = 교정 후 유의 |
| `compare_<bias/rmse>_b<k>.png`, `_no_all.png`, `_groupA.png` | GPCM 과 NRM 세 집합 비교 (`_no_all` = NRM(전체) 제외판, `_groupA` = GPCM 과 NRM(극단값 제외) 만) |

### NRM 경계모수 추정치 히스토그램 (`06_nrm_histograms.R`, `figures/nrm_histograms/`)

| 그림 | 내용 |
|---|---|
| `hist_b<k>_sf<간격>.png` | 경계모수 하나 × 채점함수 간격 하나의 추정치 분포 (3×3: 행 = 문항 심각도, 열 = 경계모수 간격). 실선 = 진모수, 파선 = 추정치 평균, x축 아래 짧은 눈금 = 추정치 하나하나 |
| `hist_b<k>_sf<간격>_extreme.png` | 같은 히스토그램(같은 x축·구간)에 극단값 제외 표시: 회색 띠 = 잘리는 구간(진모수 ± `EXTREME_CUT` 바깥, 쇄선 = 경계), 검정 = 극단값, 진회색 = 함께 제외(`EXTREME_UNIT = "rep"` 일 때만, "param" 이면 막대·범례 없음), 옅은 회색 = 남는 값, 점선 = 제외 후 평균 (패널 안 글자 없음 — 극단값 수·기준은 본문, 수는 `extreme_summary.csv`) |

- x축(`HIST_X_SCALE`): `"auto"` = 극단값이 있는 경계모수만 pseudo-log 눈금(0 근처는 거의 선형, 멀어질수록 로그 → 수천짜리 극단값과 몰려 있는 값을 한 그림에), 없으면 보통 눈금
- x축 범위는 경계모수마다 같음(세 채점함수 간격 그림 공통). 잘리는 경계가 범위 밖이면 경계선이 보이지 않음

### GPCM vs NRM 전치 비율 차이 — 조건별 검정 (`08_model_diff_by_condition.R`)

사원상호작용 검정 대신, 27개 조건마다 두 모형의 전치 비율 차이를 따로 검정함 (03·05 의 기존 분석은 그대로).

- 자료: 같은 반복을 두 모형으로 추정한 짝 자료 (두 모형 모두 분석 가능한 반복만, 03 과 같음)
- 검정 (`CELL_TEST`): `"mcnemar"`(기본) = McNemar 검정 χ² = (c − b)² / (b + c), df = 1
  (b = GPCM 만 전치, c = NRM 만 전치). 불일치 쌍이 `MCNEMAR_EXACT_MIN`(25) 미만이면 정확검정(이항검정, c ~ Bin(b + c, 0.5)) p — 이 조건은 χ² 통계량이 없으므로 표의 χ² 칸을 비움.
  `"ztest"` = 독립 두 비율 z 검정 (짝 자료의 상관을 무시하므로 참고용)
- 차이 = NRM − GPCM (%p), 95% 신뢰구간 = 차이 ± 1.96 × SE (SE = √(b + c − (c − b)²/n) / n)
- 효과크기: 조건부 승산비 = c / b (0 이 있으면 둘 다 +0.5)
- 다중비교: 27개 검정에 `P_ADJUST`(bonferroni) 교정

| 출력 | 내용 |
|---|---|
| `tables/model_diff_by_condition/cell_tests.csv` | 조건별 반복 수, GPCM·NRM 전치 비율, 차이와 95% CI, 2×2 표(둘 다 / GPCM 만 / NRM 만 / 둘 다 없음), 검정 방법, McNemar χ², p, 교정 p, 유의, 조건부 승산비 |
| `figures/model_diff_by_condition/cell_tests_3x3.png` | 3×3 차이 막대(0 위 = NRM 이 더 높음, 짙은 회색 / 아래 = GPCM 이 더 높음, 흰색) + 95% CI + 교정 후 유의 표시 |
| `summary_model_diff_by_condition.txt` | 유의한 조건 수와 방향, 조건별 결과 한 줄씩 |

### 이론 설명용 그림 (`07_theory_figures.R`, `figures/theory/`)

시뮬레이션 자료 없이 공식으로 그림 (따로 실행: `source("R_thesis/07_theory_figures.R", encoding = "UTF-8")`).
모수는 파일 맨 위 설정(`F1_*` ~ `F5_*`)에서 바꿈.

| 그림 | 내용 |
|---|---|
| `fig0_2pl_gpcm_ccc.png` | (a) 2-모수 로지스틱 모형(변별도 `F0_A` = 1, 심각도 모수 `F0_B` = 0.5)과 (b) GPCM(그림 1 과 같은 모수)의 범주별 응답확률을 좌우로 나란히 (높이 `F0_HEIGHT` = 10.5 cm). 두 범주 곡선이 만나는 θ(점, 세로 파선) = 심각도 모수 / 경계모수 |
| `fig1b_gpcm_discrimination.png` | 변별도에 따른 GPCM 범주특성곡선의 퍼짐: (a) 변별도 0.5, (b) 변별도 2.0 (`F1B_A`), 경계모수는 그림 1 과 같음(값은 적지 않음, `F1B_SHOW_B = TRUE` 면 적음), 범례 하나 |
| `fig1c_gpcm_reversed_b.png` | 경계모수 순서가 뒤바뀐 문항 (변별도 1, b = −1.2, 2.4, 1.0, `F1C_*`): 범주 3 은 어느 θ 에서도 응답 확률이 가장 높지 않음. 범주 번호는 1~4 (`F1C_CAT_FIRST`) |
| `fig1_gpcm_ccc.png` | GPCM 범주반응곡선 (범주 0~3, 변별도 `F1_A` = 1, 경계모수 −1.2, 1.0, 2.4). 세로 파선 = 경계모수, 점 = 이웃 범주 곡선이 만나는 곳 |
| `fig2_nrm_ccc_example.png` | NRM 범주반응곡선 예시 (Thissen, 1993 폭식 문항, 선택지 A~E) |
| `fig3_bias_mechanism.png` | 채점함수 간격의 불일치에 따른 GPCM 경계모수 추정 편향 기제 ((a) 과소추정, (b) 과대추정, 아래 = θ 분포) |
| `fig4a_intercept_error_b.png` | 경계모수 = 절편 모수 차이 / 기울기 모수 차이. 기울기 모수 차이 0.2(실선)·0.8(파선)에서 절편 모수 차이가 1.2 → 1.4 로 0.2 변할 때 경계모수 변화 (6 → 7, +1 / 1.5 → 1.75, +0.25). 값은 `F4A_*` |
| `fig4_sf_error_vs_b_error.png` | 채점함수 간격의 추정오차와 경계모수 추정오차의 관계 (경계모수 2, 변별도 1, 절편 오차 없음: 오차 = −b·e / (Δs + e)) |
| `fig5_sf_reversal_b.png` | 추정된 채점함수 간격에 따른 경계모수 복원값 (실제 간격 0.33, 경계모수 2, 변별도 1, 절편 오차 없음: b̂ = b·Δs/Δŝ). 같은 크기(±0.15, `F5_E`)라도 간격 감소(0.18 → 3.67, +1.67)가 간격 증가(0.48 → 1.38, −0.62)보다 변동이 크고, 간격이 음수(−0.15, `F5_REV`)면 경계모수도 음수(−4.40) |

## 그림 규칙

- 모든 3×3 그림: 행 = 문항 심각도, 열 = 경계모수 간격, x축 = 채점함수 간격 (`PANEL_ROW` 로 행·열 바꿈)
- 폭 16 cm 로 저장 (`FIG_WIDTH_CM`) — 한글에서 **원래 크기(100%)로 넣으면 글씨가 12pt** (`FONT_PT`)
  다른 폭으로 넣으면 글씨도 같은 비율로 바뀜 (예: 12 cm 로 줄이면 9pt). 해상도 600 dpi
- 흑백 인쇄: 계열마다 명도(검정·짙은 회색·옅은 회색)와 선 모양(실선·파선·점선·일점쇄선), 점 모양이 모두 다름
- 라벨은 한국어 (Bias, RMSE, GPCM, NRM, F 만 영문)

### Bias·RMSE 그림의 y축 (`Y_LIMITS`, `Y_BREAK_STEP`)

그림끼리 크기를 바로 비교할 수 있도록 값의 규모가 비슷한 분석을 묶어 **묶음마다 y축 범위를 하나로 고정**함.
기술 그림, 단순주효과(3×3·1×3), 사후검정, 단순상호작용, 단순대비, 비교 그림 모두 같은 범위를 씀 (전치 비율 그림은 해당 없음).

| 묶음 | 분석 | Bias | RMSE |
|---|---|---|---|
| A | GPCM, NRM(극단값 제외) | 분석마다 방향 결정 (아래), 0.5 간격 | 0 ~ 3.0 (0.5 간격) |
| B | NRM(전체), NRM(채점함수 전치 제외) | 자동 | 자동 |

- 묶음 기준: 극단값(|오차| ≥ `EXTREME_CUT`)이 남아 있는지. 남아 있으면 값이 수십 배 커서 한 축에 담을 수 없음
- 묶음 A 의 Bias (`"direction"`, `BIAS_DIR_LIMITS`): 분석(예: GPCM Bias b4)마다 27개 조건 Bias 를 보고 정함
  - 0 위로 가장 큰 값 > 0 아래로 가장 큰 값(절댓값) → 과대추정 경향 → −0.5 ~ 1.5
  - 그 반대 → 과소추정 경향 → −1.5 ~ 0.5
  - 짧은 쪽(0.5) 밖으로 나가는 조건이 있으면(양쪽 모두 0.5 를 넘음) → 대칭 −1.5 ~ 1.5
  - 한 분석의 그림(기술·단순주효과·단순상호작용·단순대비)은 모두 같은 범위. 고른 방향은 y_axis_report 에 적힘
  - `_groupA` 비교 그림은 GPCM 과 NRM(극단값 제외) 값을 함께 보고 같은 규칙으로 정함
- 분석 하나만 따로 (`Y_OVERRIDE`, 출력 폴더 이름으로 지정): 현재 `nrm_excl_extreme_bias_b4` = 눈금 −1 ~ 1,
  위·아래 여백 15% (`pad`) → 패널 범위 −1.3 ~ 1.3 (오차막대·문자·F 표기가 잘리거나 겹치지 않게)
- **잘림 방지**: 고정 범위(숫자, `"direction"`, `Y_OVERRIDE`)에 그 분석의 조건별 값·95% 신뢰구간이 다 담기지 않으면
  그 분석만 자동 범위로 바꿈 → 그래프가 잘리지 않음.
  예: `EXTREME_CUT` = 100 이면 NRM(극단값 제외) b4 RMSE 만 자동 범위, b1~b3 과 GPCM 은 0~3 그대로.
  y_axis_report 에 "자동(고정 범위에 다 담기지 않아 …)" 으로 적힘. 비교 그림도 값이 범위를 넘으면 그 그림 값으로 자동
- 자동(`NULL`): 묶음의 모든 그림 값(b1~b4 조건별 Bias·RMSE와 95% 신뢰구간 끝, 0 포함)을 담는 범위 + 위 12% 여유를 보기 좋은 간격으로 반올림
- 비교 그림: `_groupA` = 묶음 A 범위, 나머지 = 묶음 A·B 범위를 합친 범위
- `y_axis_report_gpcm.txt`, `y_axis_report_nrm_error.txt`: 그림마다 y축 범위, 실제 최솟값·최댓값, 범위 밖 값 수.
  범위 밖 점·오차막대는 패널 밖으로 잘리므로, 실행 중 `[주의]` 가 나오면 이 파일을 보고 `Y_LIMITS` 를 넓힘
