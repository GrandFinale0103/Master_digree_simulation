# =============================================================================
# 01_collect_data.R  (simulation1/R_thesis)
# 정규분포 27개 조건의 문항 1 추정 결과를 모아 한 번만 저장 (이후 분석 스크립트는 이 파일만 읽음)
#
# 입력
#   GPCM: output/estimated_params/*_cond[C]_rep[R]_seed[S]_est_params.csv        (06_main.R)
#   NRM : output/nrm/estimated_params/*_cond[C]_rep[R]_seed[S]_nrm.csv            (R/15_nrm_estimation.R)
#   C 넷째 자리 = 2 (정규분포)만 읽음
# 출력: R_thesis/output/data/
#   gpcm_item1.rds — 반복별 문항 1 GPCM 추정값 (b1~b4) 과 참값
#   nrm_item1.rds  — 반복별 문항 1 NRM 추정값 (a1, ak0~ak4, d0~d4, b1~b4) 과 참값
#   collect_log.txt
# =============================================================================

source("R_thesis/00_functions.R", encoding = "UTF-8")
message("[01] 결과 파일 모으기")

log_lines <- character(0)
lg <- function(...) { msg <- paste0(...); message("  ", msg); log_lines <<- c(log_lines, msg) }

read_one <- if (requireNamespace("data.table", quietly = TRUE)) {
  function(p) data.table::fread(p, data.table = FALSE, showProgress = FALSE)
} else {
  function(p) read.csv(p, stringsAsFactors = FALSE)
}

# 같은 조건·반복 파일이 여러 개면 (다시 실행한 경우) 파일 이름 순서상 마지막(최신 날짜)만 사용
dedupe_files <- function(files) {
  files <- sort(files)
  key   <- sub("^[0-9]+_", "", sub("_seed[0-9]+.*$", "", basename(files)))
  dup   <- duplicated(key, fromLast = TRUE)
  if (any(dup)) lg(sprintf("[주의] 같은 조건·반복 파일 %d개 중복 → 최신 파일만 사용", sum(dup)))
  files[!dup]
}
read_files <- function(files, reader) {
  out <- vector("list", length(files))
  for (i in seq_along(files)) {
    out[[i]] <- reader(files[i])
    if (i %% 5000 == 0) message(sprintf("    %d / %d", i, length(files)))
  }
  bind_rows(out)
}
file_code <- function(f) sub(".*_cond([0-9]+)_.*", "\\1", basename(f))
file_rep  <- function(f) as.integer(sub(".*_rep([0-9]+)_.*", "\\1", basename(f)))
as_flag   <- function(x) as.logical(toupper(as.character(x))) %in% TRUE

grid <- expand.grid(mean = IV3, interval = IV2, sf4 = IV1)[, 3:1]
grid$cond_code <- with(grid, sim1_code(sf4, interval, mean))
add_true <- function(df) {
  df <- df %>% left_join(grid, by = "cond_code")
  for (k in 1:4) df[[paste0("b", k, "_true")]] <- df$mean + df$interval * B_OFFSET[k]
  df %>% arrange(cond_code, rep_id)
}
check_counts <- function(df, label) {
  cnt <- df %>% count(cond_code, name = "n_rep")
  lg(sprintf("%s: %d개 조건, 조건당 반복 %s", label, nrow(cnt),
             if (nrow(cnt)) paste(range(cnt$n_rep), collapse = " ~ ") else "0"))
  miss <- setdiff(grid$cond_code, cnt$cond_code)
  if (length(miss)) lg(sprintf("[경고] %s 누락 조건: %s", label, paste(miss, collapse = ", ")))
}

# ── GPCM ────────────────────────────────────────────────────────────────────
gdir   <- file.path(SIM1_OUTPUT, "estimated_params")
gfiles <- list.files(gdir, pattern = "_est_params\\.csv$", full.names = TRUE)
gfiles <- dedupe_files(gfiles[file_code(gfiles) %in% grid$cond_code])
if (!length(gfiles)) stop("GPCM 결과 파일이 없습니다: ", normalizePath(gdir, mustWork = FALSE))
lg(sprintf("GPCM 파일 %d개 읽는 중...", length(gfiles)))
read_gpcm <- function(path) {
  row <- data.frame(cond_code = file_code(path), rep_id = file_rep(path), converged = FALSE,
                    b1 = NA_real_, b2 = NA_real_, b3 = NA_real_, b4 = NA_real_)
  df <- tryCatch(read_one(path), error = function(e) NULL)
  if (is.null(df) || !"b1" %in% names(df)) return(row)
  it <- df[tolower(as.character(df$item)) %in% c("item1", "1"), , drop = FALSE]
  if (!nrow(it)) it <- df[1, , drop = FALSE]
  row$converged <- as_flag(it$converged[1])
  for (k in 1:4) row[[paste0("b", k)]] <- suppressWarnings(as.numeric(it[[paste0("b", k)]][1]))
  row
}
gpcm <- add_true(read_files(gfiles, read_gpcm))
check_counts(gpcm, "GPCM")
saveRDS(gpcm, file.path(DATA_DIR, "gpcm_item1.rds"))

# ── NRM ─────────────────────────────────────────────────────────────────────
ndir   <- file.path(SIM1_OUTPUT, "nrm", "estimated_params")
nfiles <- list.files(ndir, pattern = "_nrm\\.csv$", full.names = TRUE)
nfiles <- dedupe_files(nfiles[file_code(nfiles) %in% grid$cond_code])
nrm_cols <- c("a1", paste0("ak", 0:4), paste0("d", 0:4), paste0("b", 1:4))
if (!length(nfiles)) {
  lg(sprintf("[경고] NRM 결과 파일이 없습니다: %s — 먼저 R/15_nrm_estimation.R 을 실행하세요",
             normalizePath(ndir, mustWork = FALSE)))
  if (file.exists(file.path(DATA_DIR, "nrm_item1.rds"))) file.remove(file.path(DATA_DIR, "nrm_item1.rds"))
} else {
  lg(sprintf("NRM 파일 %d개 읽는 중...", length(nfiles)))
  read_nrm <- function(path) {
    row <- data.frame(cond_code = file_code(path), rep_id = file_rep(path), converged = FALSE)
    for (nm in nrm_cols) row[[nm]] <- NA_real_
    df <- tryCatch(read_one(path), error = function(e) NULL)
    if (is.null(df) || !nrow(df)) return(row)
    row$converged <- as_flag(df$converged[1]) & as_flag(df$success[1])
    for (nm in intersect(nrm_cols, names(df))) row[[nm]] <- suppressWarnings(as.numeric(df[[nm]][1]))
    row
  }
  nrm <- add_true(read_files(nfiles, read_nrm))
  check_counts(nrm, "NRM")
  saveRDS(nrm, file.path(DATA_DIR, "nrm_item1.rds"))
}

writeLines(enc2utf8(log_lines), file.path(DATA_DIR, "collect_log.txt"), useBytes = TRUE)
