* ==========================================================
* Seminario Econometria III: Modelos de efeitos aleatorios
* Felipe Fonseca  |  Dados: nls_panel (POE5, Atividade 2)
* Rode este arquivo a partir da pasta do projeto mpa_ecnt3_2026
* ==========================================================

clear all
set more off
capture log close
log using "seminario/stata_resultados.log", replace text

use "dados/brutos/nls_panel.dta", clear
xtset id year
xtdescribe

* ----------------------------------------------------------
* 1. MQO agrupado
* ----------------------------------------------------------
regress lwage educ c.exper##c.exper c.tenure##c.tenure black south union
estimates store pool

* ----------------------------------------------------------
* 2. Efeitos fixos (educ e black sao omitidas por nao variarem no tempo)
* ----------------------------------------------------------
xtreg lwage c.exper##c.exper c.tenure##c.tenure south union, fe
estimates store fe

* ----------------------------------------------------------
* 3. Efeitos aleatorios (Swamy-Arora, padrao do Stata) com theta
* ----------------------------------------------------------
xtreg lwage educ c.exper##c.exper c.tenure##c.tenure black south union, re theta
estimates store re

* Teste LM de Breusch-Pagan (efeitos aleatorios x MQO agrupado)
xttest0

* ----------------------------------------------------------
* 4. Teste de Hausman convencional e variantes
* ----------------------------------------------------------
hausman fe re
hausman fe re, sigmamore
hausman fe re, sigmaless

* ----------------------------------------------------------
* 5. Efeitos aleatorios com erros-padrao agrupados por trabalhadora
* ----------------------------------------------------------
xtreg lwage educ c.exper##c.exper c.tenure##c.tenure black south union, re vce(cluster id)
estimates store re_rob

* ----------------------------------------------------------
* 6. Efeitos aleatorios por maxima verossimilhanca (comparacao)
* ----------------------------------------------------------
xtreg lwage educ c.exper##c.exper c.tenure##c.tenure black south union, mle
estimates store re_mle

* ----------------------------------------------------------
* 7. Hausman robusto pela abordagem de Mundlak
* ----------------------------------------------------------
foreach v in exper exper2 tenure tenure2 south union {
    bysort id: egen m_`v' = mean(`v')
}
xtreg lwage educ exper exper2 tenure tenure2 black south union ///
      m_exper m_exper2 m_tenure m_tenure2 m_south m_union, re vce(cluster id)
test m_exper m_exper2 m_tenure m_tenure2 m_south m_union

* ----------------------------------------------------------
* 8. Tabela comparativa
* ----------------------------------------------------------
estimates table pool fe re re_rob re_mle, b(%9.4f) se(%9.4f) ///
    stats(N r2 r2_w r2_b r2_o sigma_u sigma_e rho)

log close
