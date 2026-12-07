# =============================================================================
# run_all.R  (simulation1/R_thesis)
# 학위논문 분석 표·그림을 순서대로 모두 만듦
#
# 사용법: 작업 디렉토리를 simulation1/ 로 맞춘 뒤
#           source("R_thesis/run_all.R", encoding = "UTF-8")
# 먼저 필요한 것: GPCM 추정(R/06_main.R), NRM 추정(R/15_nrm_estimation.R)
#
# COLLECT = FALSE 로 두면 01_collect_data.R (결과 파일 읽기, 가장 오래 걸림)를 건너뛰고
# 이미 저장된 R_thesis/output/data/*.rds 를 사용 (설정만 바꿔 다시 분석할 때)
# =============================================================================

COLLECT <- TRUE

scripts <- c(
  if (COLLECT) "01_collect_data.R",
  "02_gpcm.R",               # GPCM 전치·Bias·RMSE
  "03_nrm_transposition.R",  # 전치 비율 GPCM vs NRM (사원혼합분산분석)
  "04_nrm_error.R",          # NRM Bias·RMSE (전체 / 극단값 제외 / 채점함수 전치 제외)
  "05_transposition_logit.R", # 전치 비율 로지스틱 회귀 버전 (GPCM 3원, GPCM vs NRM GEE)
  "06_nrm_histograms.R",      # NRM 경계모수 추정치 히스토그램 (전체 / 극단값 제외 표시)
  "07_theory_figures.R",      # 이론 설명용 그림 (시뮬레이션 자료 없이 그림)
  "08_model_diff_by_condition.R"  # GPCM vs NRM 전치 비율 차이 — 27개 조건별 McNemar 검정
)

failed <- character(0)
for (s in scripts) {
  message("\n==== ", s, " ====")
  tryCatch(source(file.path("R_thesis", s), local = new.env(parent = globalenv()), encoding = "UTF-8"),
           error = function(e) {
             message("  [오류] ", s, ": ", conditionMessage(e))
             failed <<- c(failed, sprintf("%s: %s", s, conditionMessage(e)))
           })
}
.cfg <- new.env(); sys.source("R_thesis/00_config.R", envir = .cfg, keep.source = FALSE)
if (length(failed)) {
  message("\n[주의] 실패한 스크립트가 있습니다:")
  for (f in failed) message("  - ", f)
} else {
  message(sprintf("\n완료: %s/ (tables, figures, summary_*.txt)", .cfg$OUT_DIR))
}
