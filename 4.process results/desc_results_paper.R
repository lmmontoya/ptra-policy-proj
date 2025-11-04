load("1.process data/analysis-dataset.RDS")

table(df$decision_hear1)
prop.table(table(df$decision_hear1))

length(levels(df$judge))
length(levels(df$district))

table(is.na(df$ptra_score))
23331/nrow(df)

summary(df$ptra_score)
sd(df$ptra_score, na.rm = T)

summary(df$ptra_score[df$decision_hear1 == "R"])
sd(df$ptra_score[df$decision_hear1 == "R"], na.rm = T)

summary(df$ptra_score[df$decision_hear1 == "D"])
sd(df$ptra_score[df$decision_hear1 == "D"], na.rm = T)

table(df$ptra_score > 4, useNA = "always")
prop.table(table(df$ptra_score > 4, useNA = "always"))

table(df$outcome_hear1_FTAvio)
77230+58
(77230+58)/nrow(df)
prop.table(table(df$outcome_hear1_FTAvio))

table(df$covariate18_black)
prop.table(table(df$covariate18_black))

23794.41*nrow(df)

table(judge_decision = df$decision_hear1, PTRA5 = ifelse(df$ptra_score > 4, "D", "R"))

selected_columns <- names(df)[grepl("numdays", names(df)) & grepl("FTAvio", names(df)) & grepl("hear1", names(df))]
fu <- df[, selected_columns]
fu$total = rowSums(fu)

#fu = data.frame(df$numdays_gap_hear1_FTAvio, df$numdays_detained_hear1_FTAvio, df$numdays_extradited_hear1_FTAvio, df$numdays_failed_hear1_FTAvio, df$numdays_released_hear1_FTAany)

table(df$ptra_score, df$outcome_hear1_FTAvio)

summary(df$numdays_detained_hear1_FTAvio)
