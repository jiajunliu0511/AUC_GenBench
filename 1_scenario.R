setwd(dirname(rstudioapi::getSourceEditorContext()$path))
auc_true <- 0.8099052
beta <- tribble(
  ~ beta,
  c(0.15, rep(0,3)), # SRS
  c(0.15,0.3,-0.1,0.1),#yes 
  c(0.15,0.45,-0.25,0.2)
)

# model_spec <- tribble(
#   ~sm, ~om,
#   T, T,
#   T, F,
#   F, T,
#   F, F
# )

setup <- tibble(
  # model_spec,
  auc_true,
  beta
) %>% 
  distinct() %>% 
  mutate(case = row_number(), .before = everything()) %>% 
  group_by(beta) %>% 
  # group_by(beta, sm, om) %>% 
  mutate(
    main_case = case[1]
  ) %>% 
  ungroup
if(!dir.exists("data")){dir.create("data")}
save(setup, file = "data/setup.RData")

