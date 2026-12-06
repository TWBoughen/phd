source('funcs.R')

dat_list = readRDS('../results/dat_list.rds')

nms = readRDS('../results/nms.rds')




# -------------------------------------------------------------------------
i=12
df = dat_list[[i]]
degs = counts_to_degs(df)
S = twbfn::deg_surv(degs)
f = twbfn::deg_dist(degs)
b = S$surv/f$prob
par(mfrow=c(2,2), mar=c(1,1,1,1))
plot(S$degree, b, main=nms[i], pch=20)
plot(S$degree, b, pch=20, log='xy')
plot(S, log='xy', ylim=c(1/length(degs), 1), type='l')

par(mfrow=c(1,1))

# -------------------------------------------------------------------------

library(crandep)
u=50;alpha=2;theta=0.99;shape=0.1;sigma=u;phiu=.06
x = 1:100
y = Smix2(x, u, alpha, theta, shape, sigma, phiu)/dmix2(x, u, alpha, theta, shape, sigma, phiu)

plot(x, y)


plot(x, Smix2(x, u, alpha, theta, shape, sigma, phiu), log='xy')


p = dpol(u, alpha, theta)

z =  1-(1+shape/(sigma))^(-1/shape)


p/(z+p)

z = (1-crandep::Spol(u+1, alpha, theta))/(1-crandep::Spol(u, alpha, theta))
w = (1+shape/(sigma+shape*u))^(-1/shape)

# -------------------------------------------------------------------------








