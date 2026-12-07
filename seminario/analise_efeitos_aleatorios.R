# ==========================================================
# Seminário Econometria III: Modelos de efeitos aleatórios
# Felipe Fonseca | Dados: nls_panel (POE5, Atividade 2)
# Análise em R, equivalente ao do-file efeitos_aleatorios.do
# ==========================================================

library(plm)
library(POE5Rdata)
library(sandwich)
library(lmtest)
library(nlme)

# ----------------------------------------------------------
# 0. Dados e painel
# ----------------------------------------------------------
data("nls_panel", package = "POE5Rdata")
nls_painel <- pdata.frame(nls_panel, index = c("id", "year"))
pdim(nls_painel)  # 716 trabalhadoras, 5 anos, painel balanceado

f_completa <- lwage ~ educ + exper + I(exper^2) + tenure + I(tenure^2) +
  black + south + union
f_tempo <- lwage ~ exper + I(exper^2) + tenure + I(tenure^2) + south + union

# ----------------------------------------------------------
# 1. MQO agrupado (Stata: regress)
# ----------------------------------------------------------
modelo_pool <- plm(f_completa, data = nls_painel, model = "pooling")
summary(modelo_pool)

# ----------------------------------------------------------
# 2. Efeitos fixos (Stata: xtreg, fe)
#    educ e black são omitidas porque não variam no tempo.
# ----------------------------------------------------------
modelo_ef <- plm(f_tempo, data = nls_painel, model = "within")
summary(modelo_ef)

# ----------------------------------------------------------
# 3. Efeitos aleatórios, Swamy-Arora (Stata: xtreg, re theta)
# ----------------------------------------------------------
modelo_ea <- plm(f_completa, data = nls_painel, model = "random",
                 random.method = "swar")
summary(modelo_ea)

# Componentes de variância e alfa (chamado de theta no plm e no Stata).
comp <- ercomp(modelo_ea)
comp
sigma2_u <- comp$sigma2[["id"]]
sigma2_e <- comp$sigma2[["idios"]]
rho <- sigma2_u / (sigma2_u + sigma2_e)
rho

# Wald de significância conjunta (Stata: Wald chi2(8) = 860,08).
b_ea <- coef(modelo_ea)
wald_ea <- as.numeric(t(b_ea[-1]) %*% solve(vcov(modelo_ea)[-1, -1]) %*% b_ea[-1])
wald_ea

# ----------------------------------------------------------
# 4. Teste LM de Breusch-Pagan (Stata: xttest0)
# ----------------------------------------------------------
plmtest(modelo_pool, type = "bp")
qchisq(c(0.95, 0.99), df = 1)  # valores críticos a 5% e 1%

# ----------------------------------------------------------
# 5. Teste de Hausman convencional (Stata: hausman fe re)
# ----------------------------------------------------------
phtest(modelo_ef, modelo_ea)
qchisq(c(0.95, 0.99), df = 6)  # valores críticos a 5% e 1%

# Diferenças EF - EA em erros-padrão da diferença (por que union e south).
comuns <- names(coef(modelo_ef))
dif <- coef(modelo_ef)[comuns] - coef(modelo_ea)[comuns]
ep_dif <- sqrt(diag(vcov(modelo_ef)[comuns, comuns] - vcov(modelo_ea)[comuns, comuns]))
round(dif / ep_dif, 2)

# ----------------------------------------------------------
# 6. R² do plm e os três R² do Stata (within, between, overall)
# ----------------------------------------------------------
summary(modelo_ea)$r.squared  # R² da regressão transformada (plm)

X <- model.matrix(modelo_ea, model = "pooling")
y <- nls_panel$lwage
yhat <- as.numeric(X %*% coef(modelo_ea))
id <- nls_panel$id
c(
  within  = cor(y - ave(y, id), yhat - ave(yhat, id))^2,
  between = cor(tapply(y, id, mean), tapply(yhat, id, mean))^2,
  overall = cor(y, yhat)^2
)

# ----------------------------------------------------------
# 7. Erros-padrão robustos agrupados por trabalhadora
#    (Stata: xtreg, re vce(cluster id))
# ----------------------------------------------------------
v_hc0 <- vcovHC(modelo_ea, method = "arellano", type = "HC0", cluster = "group")
v_sss <- vcovHC(modelo_ea, method = "arellano", type = "sss", cluster = "group")
coeftest(modelo_ea, vcov. = v_hc0)  # sem correção de amostra finita
coeftest(modelo_ea, vcov. = v_sss)  # com a correção do Stata

# ----------------------------------------------------------
# 8. Hausman robusto pela regressão de Mundlak
#    (Stata: médias m_* e test m_*)
# ----------------------------------------------------------
variaveis_tempo <- c("exper", "exper2", "tenure", "tenure2", "south", "union")
dados_mundlak <- nls_panel
for (v in variaveis_tempo) {
  dados_mundlak[[paste0("m_", v)]] <- ave(dados_mundlak[[v]], dados_mundlak$id)
}
painel_mundlak <- pdata.frame(dados_mundlak, index = c("id", "year"))
f_mundlak <- as.formula(paste(
  "lwage ~ educ + black +", paste(variaveis_tempo, collapse = " + "), "+",
  paste0("m_", variaveis_tempo, collapse = " + ")
))
modelo_mundlak <- plm(f_mundlak, data = painel_mundlak, model = "random")

wald_mundlak <- function(tipo) {
  v <- vcovHC(modelo_mundlak, method = "arellano", type = tipo, cluster = "group")
  i <- grep("^m_", names(coef(modelo_mundlak)))
  b <- coef(modelo_mundlak)[i]
  as.numeric(t(b) %*% solve(v[i, i]) %*% b)
}
c(HC0 = wald_mundlak("HC0"), sss = wald_mundlak("sss"))  # Stata: 17,26

# Versão pronta do plm (método auxiliar): dá 55, por testar o bloco errado
# de coeficientes quando o modelo inclui educ e black.
vcov_cluster <- function(x) vcovHC(x, method = "arellano", type = "HC0", cluster = "group")
phtest(lwage ~ educ + exper + exper2 + tenure + tenure2 + black + south + union,
       data = nls_painel, method = "aux", vcov = vcov_cluster)

# ----------------------------------------------------------
# 9. Sensibilidade ao método de estimação das variâncias
# ----------------------------------------------------------
for (m in c("swar", "amemiya", "walhus", "nerlove")) {
  modelo <- plm(f_completa, data = nls_painel, model = "random", random.method = m)
  cat(m, ": alfa =", round(ercomp(modelo)$theta, 3),
      " educ =", round(coef(modelo)[["educ"]], 4),
      " union =", round(coef(modelo)[["union"]], 4), "\n")
}

# Máxima verossimilhança (Stata: xtreg, mle)
modelo_ml <- lme(f_completa, random = ~ 1 | id, data = nls_panel, method = "ML")
summary(modelo_ml)
logLik(modelo_ml)  # Stata: -206,83
