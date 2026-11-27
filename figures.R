library(ggplot2)
library(httpgd)
library(robDeepTS)

hgd()

x <- seq(-6, 6, by = 0.01)
y <- hampel2(x)
gg_df <- data.frame(x = x, y = y)
ggplot(gg_df, aes(x = x, y = y)) + geom_line() + theme_minimal()
