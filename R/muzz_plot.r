# 加载必要的包
library(Biobase)
library(Mfuzz)
library(tidyverse)
group_data <- read_csv("group.csv")
expression_data <- read_csv("testdata.csv")
group_mean <- expression_data %>%
  pivot_longer(-gene, names_to = "Sample", values_to = "Expression") %>%
  left_join(group_data, by = "Sample") %>%
  group_by(gene, Group) %>%
  summarise(Mean = mean(Expression)) %>%
  pivot_wider(names_from = Group, values_from = Mean) %>%
  column_to_rownames("gene")
eset <- ExpressionSet(assayData = as.matrix(group_mean))
eset <- filter.NA(eset, thres = 0.25)
eset <- fill.NA(eset, mode = "mean")
eset <- filter.std(eset,min.std=0.1)
eset <- standardise(eset)
m1 <- mestimate(eset)
set.seed(123)
cl <- mfuzz(eset, c = 9, m = m1)
mfuzz.plot(
  eset,
  cl,
  mfrow = c(3, 3),
new.window = FALSE,
  time.labels = colnames(eset))