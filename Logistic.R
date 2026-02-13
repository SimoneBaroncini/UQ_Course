
library(latex2exp)

set.seed(361)

dataset <- read.csv("Logistic.csv")

dataset$resp <- ifelse(dataset$n_exac == 0, 0, 1)

model <- glm(resp ~ AUC, data = dataset, family = binomial(link = "logit"))
summary(model)

cat("Beta_0 = ", model$coefficients[1], '\nBeta_1 = ', model$coefficients[2])

x <- seq(0, 10000, length.out = 10000)
y <- 1/(1+exp(-model$coefficients[1]-model$coefficients[2]*x))
plot(x,y,ylim = c(0,1))

hist(dataset$AUC[dataset$DOSE==20], freq = FALSE)
lines(density(dataset$AUC[dataset$DOSE==20]), col = 'red', lwd = 2)
# exp:
# lambda_hat <- 1 / mean(dataset$AUC[dataset$DOSE==20])
# curve(dexp(x, rate = lambda_hat),
#      col = "blue", lwd = 2, add = TRUE)
# log-normal:
curve(dlnorm(x, meanlog = mean(log(dataset$AUC[dataset$DOSE==20])),
             sdlog = sd(log(dataset$AUC[dataset$DOSE==20]))),
      col = "green", lwd = 2, add = TRUE)
# gamma:
curve(dgamma(x, shape = mean(dataset$AUC[dataset$DOSE==20])^2 / var(dataset$AUC[dataset$DOSE==20]), 
             scale = var(dataset$AUC[dataset$DOSE==20]) / mean(dataset$AUC[dataset$DOSE==20])),
    col = "orange", lwd = 2, add = TRUE)

cat("Shape 20 = ", mean(dataset$AUC[dataset$DOSE==20])^2 / var(dataset$AUC[dataset$DOSE==20]),
    '\nScale 20 = ', var(dataset$AUC[dataset$DOSE==20]) / mean(dataset$AUC[dataset$DOSE==20]))

hist(dataset$AUC[dataset$DOSE==40], freq = FALSE)
lines(density(dataset$AUC[dataset$DOSE==40]), col = 'red', lwd = 2)
# log-normal:
curve(dlnorm(x, meanlog = mean(log(dataset$AUC[dataset$DOSE==40])),
             sdlog = sd(log(dataset$AUC[dataset$DOSE==40]))),
      col = "green", lwd = 2, add = TRUE)
# gamma:
curve(dgamma(x, shape = mean(dataset$AUC[dataset$DOSE==40])^2 / var(dataset$AUC[dataset$DOSE==40]), 
             scale = var(dataset$AUC[dataset$DOSE==40]) / mean(dataset$AUC[dataset$DOSE==40])),
      col = "orange", lwd = 2, add = TRUE)

cat("Shape 40 = ", mean(dataset$AUC[dataset$DOSE==40])^2 / var(dataset$AUC[dataset$DOSE==40]),
    '\nScale 40 = ', var(dataset$AUC[dataset$DOSE==40]) / mean(dataset$AUC[dataset$DOSE==40]))

beta0 = 0.57
beta1 = -0.000322

x <- seq(0, 6000, length.out = 6000)
y_or <- 1/(1+exp(-beta0-beta1*x))
plot(x,y_or,ylim = c(0,1), col = 3, type='l',lwd=4,xlab = TeX(r"($AUC_{\tau,ss}$)"),
     ylab = TeX(r'($\theta_i$)'))

shape_hat_20 <- 12.38
scale_hat_20 <- 227.96

shape_hat_40 <- 14.14
scale_hat_40 <- 286.09

new_20 <- rgamma(67, shape = shape_hat_20, scale = scale_hat_20)
new_40 <- rgamma(65, shape = shape_hat_40, scale = scale_hat_40)
plac <- rep(0, times = 67)

col1 <- rgb(0.2, 0.4, 0.8, 0.4)
col2 <- rgb(0.9, 0.3, 0.2, 0.4)
hist(new_20, breaks = pretty(range(c(new_20, new_40), na.rm = TRUE), n = 20), freq = FALSE, col = col1, border = "white",
     xlab = TeX(r"($AUC_{\tau,ss}$)"), xlim = c(1300, 5500), main = '')
hist(new_40, breaks = pretty(range(c(new_20, new_40), na.rm = TRUE), n = 20), freq = FALSE, col = col2, border = "white", add = TRUE)

curve(dgamma(x, shape = shape_hat_20, scale = scale_hat_20),
      col = rgb(0.2, 0.4, 0.8), lwd = 2, add = TRUE)
curve(dgamma(x, shape = shape_hat_40, scale = scale_hat_40),
      col = rgb(0.9, 0.3, 0.2), lwd = 2, add = TRUE)
legend("topright", 
       legend = c("20 mg", "40 mg"), 
       col = c(col1, col2), 
       lty = 0, pch = 15, cex = 0.9, bty = 'n')

new_auc <- c(new_20, new_40, plac)
theta <- 1/(1+exp(-beta0-beta1*new_auc))

plot(x,y_or,ylim = c(0,1), col = 3, type='l',lwd=1.5,xlab = TeX(r"($AUC_{\tau,ss}$)"),
     ylab = TeX(r'($\theta_i$)'))
points(new_auc[1:67], theta[1:67], type = 'p', ylim = c(0,1),
     xlim = c(0, 6000), col = col1, lwd = 2)
points(new_auc[68:132], theta[68:132], type = 'p', ylim = c(0,1),
     xlim = c(0, 6000), col = col2, lwd = 2)
points(new_auc[133:199], theta[133:199], type = 'p', ylim = c(0,1),
       xlim = c(0, 6000), col = 'black', lwd = 2)
legend("topright", 
       legend = c("20 mg", "40 mg", 'Placebo'), 
       col = c(col1, col2, 'black'), 
       lty = 0, pch = 15, cex = 0.9, bty = 'n')

samples <- rbinom(n = length(theta), size = 1, prob = theta)

plot(x,y_or,ylim = c(-0.1,1.1), col = 3, type='l',lwd=1.5,xlab = TeX(r"($AUC_{\tau,ss}$)"),
     ylab = TeX(r'($\theta_i$)'))
points(new_auc[1:67], samples[1:67]+0.05, type = 'p', ylim = c(0,1),
       xlim = c(0, 6000), col = col1, lwd = 2)
points(new_auc[68:132], samples[68:132]-0.05, type = 'p', ylim = c(0,1),
       xlim = c(0, 6000), col = col2, lwd = 2)
points(new_auc[133:199], samples[133:199], type = 'p', ylim = c(0,1),
       xlim = c(0, 6000), col = 'black', lwd = 2)
legend("right", 
       legend = c("20 mg", "40 mg", 'Placebo'), 
       col = c(col1, col2, 'black'), 
       lty = 0, pch = 15, cex = 0.9, bty = 'n')

nmodel <- glm(samples ~ new_auc, family = binomial(link = "logit"))
summary(nmodel)
cat("Beta_0 = ", nmodel$coefficients[1], '\nBeta_1 = ', nmodel$coefficients[2])

y_new <- 1/(1+exp(-nmodel$coefficients[1]-nmodel$coefficients[2]*x))
plot(x,y_or,ylim = c(0,1), col = 3, type='l',lwd=3,xlab = TeX(r"($AUC_{\tau,ss}$)"),
     ylab = TeX(r'($\theta_i$)'))
lines(x,y_new,ylim = c(0,1), col = 6, type='l',lwd=3,xlab = TeX(r"($AUC_{\tau,ss}$)"),
     ylab = TeX(r'($\theta_i$)'))
legend("topright", 
       legend = c("Original", "Fitted"), 
       col = c(3, 6), 
       lty = 1, cex = 0.9, bty = 'n', lwd = 3)

B <- 10000
coll_beta0 <- rep(0, times = B)
coll_beta1 <- rep(0, times = B)
for(i in 1:B){
  j <- sample(1:199, 199, replace = TRUE)
  repmodel <- glm(samples[j] ~ new_auc[j], family = binomial(link = "logit"))
  coll_beta0[i] <- repmodel$coefficients[1]
  coll_beta1[i] <- repmodel$coefficients[2]
}

hist(coll_beta0, freq = FALSE, main = '', xlab = TeX(r"($\beta_0$)"))
lines(density(coll_beta0), col = 'red', lwd = 2)
# normal:
curve(dnorm(x, mean = mean(coll_beta0), sd = sd(coll_beta0)),
      col = "blue", lwd = 2, add = TRUE, lty = 2)
legend("topright", 
       legend = c("Kernel", "Normal"), 
       col = c('red', 'blue'), 
       lty = c(1,2), cex = 0.9, bty = 'n', lwd = 2)

cat("Mean = ", mean(coll_beta0), '\nSD = ',sd(coll_beta0))

hist(coll_beta1, freq = FALSE, main = '', xlab = TeX(r"($\beta_1$)"), xlim = c(-7e-04, -1e-04))
lines(density(coll_beta1), col = 'red', lwd = 2)
# normal:
curve(dnorm(x, mean = mean(coll_beta1), sd = sd(coll_beta1)),
      col = "blue", lwd = 2, add = TRUE, lty = 2)
legend("topright", 
       legend = c("Kernel", "Normal"), 
       col = c('red', 'blue'), 
       lty = c(1,2), cex = 0.9, bty = 'n', lwd = 2)

cat("Mean = ", mean(coll_beta1), '\nSD = ',sd(coll_beta1))

avg <- cumsum(coll_beta0) / seq_along(coll_beta0)
plot(avg, log = 'y', type = 'l', lwd = 2.5,
     xlab = 'Number of bootstrap samples', ylab = 'Mean')
abline(h = nmodel$coefficients[1], col = 'red', lwd = 2, lty = 2)
legend("bottomright", 
       legend = 'Fitted coefficient', 
       col = 'red', 
       lty = 2, cex = 0.9, bty = 'n', lwd = 2)

error <- abs(avg-nmodel$coefficients[1])
plot(error, log = 'y', type = 'l', lwd = 2.5,
     xlab = 'Number of bootstrap samples', ylab = 'Error')

alpha <- cumsum(coll_beta0^2) / seq_along(coll_beta0)
plot(alpha, log = 'y', type = 'l', lwd = 2.5,
     xlab = 'Number of bootstrap samples', ylab = '2nd order moment')

avg <- cumsum(coll_beta1) / seq_along(coll_beta1)
plot(abs(avg), type = 'l', lwd = 2.5, log = 'y',
     xlab = 'Number of bootstrap samples', ylab = '|Mean|') # !!! plottato -avg
abline(h = -nmodel$coefficients[2], col = 'red', lwd = 2, lty = 2)
legend("bottomright", 
       legend = '|Fitted coefficient|', 
       col = 'red', 
       lty = 2, cex = 0.9, bty = 'n', lwd = 2)

error <- abs(avg-nmodel$coefficients[2])
plot(error, log = 'y', type = 'l', lwd = 2.5,
     xlab = 'Number of bootstrap samples', ylab = 'Error')

alpha <- cumsum(coll_beta1^2) / seq_along(coll_beta1)
plot(alpha, log = 'y', type = 'l', lwd = 2.5,
     xlab = 'Number of bootstrap samples', ylab = '2nd order moment')


