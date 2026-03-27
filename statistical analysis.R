library(ggplot2)


i <- read.csv("group.csv")
df <- read.csv("data.csv",row.names = 1)

FC <- apply(df, 2, function(x){
  mean(x[i$group == 1]) / mean(x[i$group == 2])
})
FC

p.value <- apply(df, 2, function(x) {
  t.test(x[i$group == 1], x[i$group == 2], 
         alternative = "two.sided", paired = FALSE)$p.value
})

marker <- data.frame(Feature=rownames(t(df)),FC = FC, p.value = p.value)
rownames(marker) <- rownames(t(df))

write.csv(marker, file = "P-value.csv", row.names = FALSE)