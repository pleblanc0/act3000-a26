################################################################################
#### Théorie du risque - Automne 2026 ##########################################
#### École d'actuariat - Université Laval ######################################
#### Ateliers - Partie 6 #######################################################
#### Auteur : Philippe Leblanc #################################################
################################################################################

#===============================================================================
#== Exercices informatiques du Chapitre 4 ======================================
#== Introduction à la théorie des copules ======================================
#===============================================================================

###
### Question 4
###

rm(list = ls())

theta <- 0.8; alpha <- 0.6
q <- c(0.2, 0.3); b <- c(100, 400)
delta <- alpha * sqrt(prod(q * (1 - q)))

## a)
p11 <- q[1] * q[2] + delta
p10 <- q[1] - p11
p01 <- q[2] - p11
p00 <- 1 - p10 - p01 - p11

# validation
sum(p00, p10, p01, p11)

## b)
p00

## c)
C.fgm <- function(u, v) u * v * (1 + theta * (1 - u) * (1 - v))
Fb12 <- function(x1, x2) C.fgm(punif(x1, 0, b[1]), punif(x2, 0, b[2])) 

prob <- (
    Fb12(65, 361) - Fb12(36, 361) - Fb12(65, 243) + Fb12(36, 243)
)
prob

# attention, la question concerne B1 et B2. si on demandait
# pour X1 et X2, il faudrait multiplier 'prob' par p11

## d) Cov(U1, U2) = intégrale sur [0, 1] x [0, 1] de C(u, v) - uv
#     on obtient theta * (intégrale sur [0, 1] de x(1 - x))^2 = theta * 6^-2
CovB1B2 <- prod(b) * theta/36
CovB1B2

## e)
EspB <- b/2

EspX <- q * EspB
EspS <- sum(EspX)

## f)
EspB1B2 <- CovB1B2 + prod(EspB)
EspX1X2 <- p11 * EspB1B2

CovX1X2 <- EspX1X2 - prod(EspX)
CovX1X2

## g)
VarX <- q * b^2/3 - EspX^2
VarS <- sum(VarX) + 2 * CovX1X2


###
### Question 7
###

rm(list = ls())

# paramètres de la Pareto et de la copule
al <- 1.5; lam <- 5; theta <- 2

# marginales exponentielles
Fx <- function(x) 1 - (lam/(lam + x))^al

# expression de la copule
C.clayton <- function(u, v) (u^(-theta) + v^(-theta) - 1)^(-1/theta)

# fonction de répartition conjointe
Fx12 <- function(x1, x2) C.clayton(Fx(x1), Fx(x2))

# méthode des rectangles
rectangles <- function(s, m, F)
{
    n <- 2^m; h <- s/n
    masse <- function(i, y) F(i * h, y) - F((i - 1) * h, y)

    lower <- sum(sapply(seq_len(n - 1), function(i) masse(i, (n - i) * h)))
    upper <- sum(sapply(seq_len(n), function(i) masse(i, (n + 1 - i) * h)))

    c(lower = lower, upper = upper)
}

##
## a)
##

a <- c(600, 800); b <- c(400, 500)
Fx12(a[2], b[2]) - Fx12(a[1], b[2]) - Fx12(a[2], b[1]) + Fx12(a[1], b[1])

##
## b)
##

rectangles(s = 800, m = 12, F = Fx12)


###
### Question 8
###

rm(list = ls())

th12  <-  3/4; th13  <- -1/4; th23  <- -1/4; th123 <-  1/4

C.fgm <- function(u1, u2, u3) u1 * u2 * u3 * (
    1 +
    th12  * (1 - u1) * (1 - u2) +
    th13  * (1 - u1) * (1 - u3) +
    th23  * (1 - u2) * (1 - u3) +
    th123 * (1 - u1) * (1 - u2) * (1 - u3)
)

## a)
contraintes <- c(
    1 + th12 + th13 + th23 + th123,
    1 + th12 - th13 - th23 - th123,
    1 - th12 + th13 - th23 - th123,
    1 - th12 - th13 + th23 + th123,
    1 - th12 - th13 + th23 - th123,
    1 - th12 + th13 - th23 + th123,
    1 + th12 - th13 - th23 + th123,
    1 + th12 + th13 + th23 - th123
)
all(contraintes >= 0)

## b)
c(rho12 = th12/3, rho13 = th13/3, rho23 = th23/3)

## c)
prob.region<- function(a, b)
{
    C.fgm(b[1], b[2], b[3]) - C.fgm(a[1], b[2], b[3]) -
    C.fgm(b[1], a[2], b[3]) - C.fgm(b[1], b[2], a[3]) +
    C.fgm(a[1], a[2], b[3]) + C.fgm(a[1], b[2], a[3]) +
    C.fgm(b[1], a[2], a[3]) - C.fgm(a[1], a[2], a[3])
}

prob.region(c(0.1, 0.2, 0.4), c(0.3, 0.7, 0.5))

## d)
C.fgm(0.7, 0.7, 0.7) / C.fgm(1, 0.7, 0.7)

## e)
# ici on exprime f_{U1, U2, U3}(u1, u2, u3) = A(u2, u3) + (1 - 2u1) B(u2, u3)
# où A() est la densité marginale du couple (U2, U3), f_{U2, U3}(u2, u3)
A <- function(u2, u3) 1 + th23 * (1 - 2 * u2) * (1 - 2 * u3)
B <- function(u2, u3) (
    th12  * (1 - 2 * u2) +
    th13  * (1 - 2 * u3) +
    th123 * (1 - 2 * u2) * (1 - 2 * u3)
)

# note: on obtient f_U1|{U2, U3}(u) = (A + (1 - 2u)B)/A = 1 + (1 - 2u)B/A
#       on intègre F_U1|{U2, U3}(u) u + u * (1 - u) * B/A
#       F1.cond = f_{U1, U2, U3}(u1, u2, u3)/f_{U2, U3}(u2, u3)
#       qu'on exprime avec A et B pour simplifier
F1.cond <- function(u1, u2, u3) u1 * (1 + (1 - u1) * B(u2, u3) / A(u2, u3))
F1.cond(0.7, 0.7, 0.7)

## f)
EU1.cond <- function(u2, u3)
{
    1/2 - B(u2, u3) / (6 * A(u2, u3))
}

tab.f <- expand.grid(u2 = c(0.1, 0.9), u3 = c(0.1, 0.9))
tab.f$esperance <- EU1.cond(tab.f$u2, tab.f$u3)
tab.f

## g)
Fx <- function(x) pexp(x, rate = 1/10)

# (i)
prob.region(Fx(c(12, 17, 14)), Fx(c(35, 28, 32)))

# (ii)
F1.cond(Fx(30), Fx(30), Fx(30))

# (iii)
EX1.cond <- function(x2, x3)
{
    u2 <- Fx(x2)
    u3 <- Fx(x3)
    10 - 5 * B(u2, u3) / A(u2, u3)
}

tab.g <- expand.grid(x2 = c(2, 30), x3 = c(2, 30))
tab.g$esperance <- EX1.cond(tab.g$x2, tab.g$x3)
tab.g


###
### Question 12
###

rm(list = ls())

lam <- 10; gam <- 10.889335
n <- 2^8; k <- 0:(n - 1)

# note: log1p(x) = log(1 + x) et expm1(x) = exp(x) - 1 avec meilleure précision
Frank <- function(u, v) (
    -log1p(expm1(-gam * u) * expm1(-gam * v) / expm1(-gam)) / gam
)

# fonction de répartition marginale de M1 et M2
Fm <- function(k) ppois(k, lam)

# fonction de répartition conjointe de M1 et M2
F12 <- function(k1, k2) Frank(Fm(k1), Fm(k2))

# fonction de masse conjointe de M1 et M2
f12.f <- function(k1, k2) (
    F12(k1, k2) - F12(k1 - 1, k2) - F12(k1, k2 - 1) + F12(k1 - 1, k2 - 1)
)
f12 <- outer(k, k, f12.f)

##
## a)
##
CovM <- sum(outer(k, k) * f12) - lam^2

##
## b)
##
EspN <- 2 * lam
VarN <- 2 * lam + 2 * CovM

##
## c)
##
s <- 0:(2 * (n - 1))
somme <- outer(k, k, '+')

fn <- sapply(s, function(x) sum(f12[somme == x]))
fn[c(0, 10, 20) + 1]

##
## d)
##
VaR <- function(u) s[min(which(cumsum(fn) >= u))]
VaR(0.99)

TVaR <- function(u) sum(pmax(s - VaR(u), 0) * fn)/(1 - u) + VaR(u)
TVaR(0.99)


###
### Question 14
###

rm(list = ls())


set.seed(20261126); m <- 10000

V <- matrix(runif(3 * m), nrow = m, ncol = 3, byrow = TRUE)

V0 <- V[, 1]; V1 <- V[, 2]; V2 <- V[, 3]
V0[c(1, 2, m)]
V1[c(1, 2, m)]
V2[c(1, 2, m)]

simuler <- function(alpha)
{
    theta <- qgamma(V0, shape = 1 / alpha, rate = 1)

    Y1 <- qexp(V1, rate = theta)
    Y2 <- qexp(V2, rate = theta)

    U1 <- (1 + Y1)^(-1 / alpha)
    U2 <- (1 + Y2)^(-1 / alpha)

    X1 <- qexp(U1, rate = 1 / 1000)
    X2 <- 800 * ((1 - U2)^(-1 / 1.8) - 1)

    data.frame(U1, U2, X1, X2, S = X1 + X2)
}

sim1  <- simuler(1)
sim5  <- simuler(5)
sim10 <- simuler(10)

head(sim1)

head(sim1[, c('U1', 'U2')])
head(sim1[, c('X1', 'X2')])
head(sim1$S)

kappa <- 0.95

risque <- function(sim, alpha)
{
    S <- sort(sim$S)
    m <- length(S)
    rang <- round(m * kappa)

    data.frame(
        alpha = alpha,
        kappa = kappa,
        VaR   = S[rang],
        TVaR  = sapply(rang, function(i) mean(S[(i + 1):m]))
    )
}

resultat.d <- rbind(risque(sim1, 1), risque(sim5, 5), risque(sim10, 10))
print(resultat.d, row.names = FALSE)

seuils <- 500 * (0:10)

esperances <- function(sim, alpha)
{
    S  <- sim$S
    X1 <- sim$X1

    data.frame(
        alpha = alpha,
        d = seuils,
        Excedent = sapply(seuils, function(d) mean(pmax(S - d, 0))),
        Contribution_X1 = sapply(seuils, function(d) mean(X1 * (S > d)))
    )
}

resultat.ef <- rbind(
    esperances(sim1, 1),
    esperances(sim5, 5),
    esperances(sim10, 10)
)

print(resultat.ef, row.names = FALSE)


###
### Question 15
###

rm(list = ls())

set.seed(20221126); m <- 1000
alpha <- 5; kappa <- 0.95

V <- matrix(runif(2 * m), ncol = 2, byrow = TRUE)
V1 <- V[, 1]
V2 <- V[, 2]

## a)
U1 <- V1
U2 <- (1 + U1^(-alpha) * (V2^(-alpha / (1 + alpha)) - 1))^(-1 / alpha)

## b)
X1 <- qlnorm(U1, log(300) - 1/2, 1)
X2 <- qgamma(U2, 3, 1/100)

## c)
S <- X1 + X2
S[c(1, 2, m)]

# vérifications
head(data.frame(V1, V2, U1, U2, X1, X2, S), 3)

## d

# (i)
Fs.1000 <- mean(S <= 1000)

# (ii)
VaR <- sort(S)[ceiling(kappa * m)]
TVaR <- mean(S[S > VaR])
# TVaR <- mean(sort(S)[(ceiling(kappa * m) + 1):m])     # même valeur

# (iii)
TVaR.X1 <- mean(X1[S > VaR])
TVaR.X2 <- mean(X2[S > VaR])

c(Fs.1000 = Fs.1000, VaR = VaR, TVaR = TVaR,
  TVaR.X1 = TVaR.X1, TVaR.X2 = TVaR.X2)


###
### Question 17
###

rm(list = ls())

lam <- 10; gam <- 5
n <- 2^8; k <- 0:(n - 1)
u <- 0.99

Clayton <- function(u, v) (u^(-gam) + v^(-gam) - 1)^(-1/gam)
Fm <- function(x) ppois(x, lam)

fm1m2.f <- function(k1, k2) (
    Clayton(Fm(k1), Fm(k2)) - Clayton(Fm(k1 - 1), Fm(k2)) -
    Clayton(Fm(k1), Fm(k2 - 1)) + Clayton(Fm(k1 - 1), Fm(k2 - 1))
)
fm1m2 <- outer(k, k, fm1m2.f)

## a)
c(f56 = fm1m2[5 + 1, 6 + 1],
  f77 = fm1m2[7 + 1, 7 + 1])

## b)
EspM1M2 <- sum(outer(k, k) * fm1m2)
CovM1M2 <- EspM1M2 - lam^2
CovM1M2

## c)
EspN <- 2 * lam
VarN <- 2 * lam + 2 * CovM1M2
c(EspN = EspN, VarN = VarN)

## d)
s <- 0:(2 * max(k))
somme <- outer(k, k, '+')
fn <- sapply(s, function(s) sum(fm1m2[somme == s]))

c(p0 = fn[0 + 1], p10 = fn[10 + 1], p20 = fn[20 + 1])

## e)
VaR <- function(u) s[min(which(cumsum(fn) >= u))]
VaR(u)

TVaR <- function(u) sum(pmax(s - VaR(u), 0) * fn)/(1 - u) + VaR(u)
TVaR(u)
