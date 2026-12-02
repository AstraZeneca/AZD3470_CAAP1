# Figure 1G: geometric-mean GI50 (95% CI), MTAP differential and unpaired t test on log10 GI50 (n = 239).
# Also writes the per-line table used by figure_1F_code.py.

source("horizon_data.R")

depmap <- read_csv("data/DepMap_for_PRMT5.csv") %>% dplyr::select(DepMap_ID = depmapId, MTAP_RNA)
ccle_expression <- read_csv("data/CCLE_expression_v2.csv", col_select = c(1, `MTAP (4507)`))
colnames(ccle_expression) <- c("DepMap_ID", "MTAP_RNA_ccle")

fig1 <- azd3470 %>%
  left_join(depmap, by = "DepMap_ID") %>%
  left_join(ccle_expression, by = "DepMap_ID") %>%
  mutate(MTAP_TPM = 2^coalesce(MTAP_RNA, MTAP_RNA_ccle) - 1,
         flag = coalesce(MTAP_status == "MTAP WT" & MTAP_TPM < 1, FALSE))

fig1 %>%
  dplyr::select(Cell_Line_Name, CancerType, MTAP_CN, MTAP_status, GI50, log10_GI50, MTAP_TPM, flag) %>%
  write_tsv("output/figure_1_AZD3470_table.tsv")

geomean_ci <- fig1 %>%
  group_by(MTAP_status) %>%
  summarise(n = n(),
            geomean_GI50 = 10^mean(log10_GI50),
            lower_95CI = 10^t.test(log10_GI50)$conf.int[1],
            upper_95CI = 10^t.test(log10_GI50)$conf.int[2])
geomean_ci$MTAP_differential <- geomean_ci$geomean_GI50[geomean_ci$MTAP_status == "MTAP WT"] /
  geomean_ci$geomean_GI50[geomean_ci$MTAP_status == "MTAP DEL"]
geomean_ci$t_test_p <- t.test(log10_GI50 ~ MTAP_status, data = fig1, var.equal = TRUE)$p.value
write_tsv(geomean_ci, "output/figure_1G_geomean_GI50.tsv")
print(geomean_ci)
