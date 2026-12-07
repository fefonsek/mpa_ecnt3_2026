# Perguntas prováveis e sugestões de resposta

Seminário *Modelos de efeitos aleatórios: estimação e comparação em R e Stata*. Econometria III, Prof. Dr. Washington S. da Silva, Avaliação 2, 07/12/2026.

## 1. Se o Hausman rejeita, por que apresentar o modelo de efeitos aleatórios?

Porque ele responde a uma pergunta que o efeito fixo não responde: qual é a associação entre salário e variáveis que não mudam no tempo, como educação e raça. O EF elimina essas variáveis junto com $u_i$. O EA consegue estimá-las porque mantém $(1-\theta)$ da variação entre pessoas. O preço é a hipótese $E(u_i \mid X_i) = 0$, e o Hausman mostra que essa hipótese é pouco plausível aqui. Por isso a conclusão é usar o EF para as variáveis que mudam no tempo e ler o coeficiente de `educ` com cautela, provavelmente como um limite superior se a habilidade não observada se correlaciona positivamente com a escolaridade.

## 2. O que exatamente é o $\hat\alpha$ (theta no `plm` e no Stata) e por que ele vale 0,744?

É a fração da média individual que o EA subtrai de cada variável. A fórmula, na notação da Aula 2, é $\hat\alpha = 1 - \sqrt{\hat\sigma_e^2 / (\hat\sigma_e^2 + T\hat\sigma_u^2)}$. Com $\sigma_u^2 = 0{,}108$, $\sigma_e^2 = 0{,}038$ e $T = 5$, dá 0,744. Se $\sigma_u^2$ fosse zero, $\hat\alpha$ seria zero e o EA viraria MQO agrupado. Se $T$ ou $\sigma_u^2$ crescessem muito, $\hat\alpha$ iria para 1 e o EA se aproximaria do EF. Atenção: isso não garante que cada coeficiente de EA fique numericamente entre os de MQO e EF (Aula 2).

## 3. Por que o R² do R e o do Stata são diferentes? Qual está certo?

Os dois estão certos; são definições diferentes. O `plm` reporta o R² do MQO aplicado aos dados quase-diferenciados (0,194). O Stata reporta três R² calculados com os dados originais, como correlação ao quadrado entre $y$ e $x'\hat\beta$: within (0,141), between (0,354) e overall (0,319). Reproduzi os três no R e eles batem. No EA, o R² não serve para escolher modelo, porque o estimador não minimiza a soma dos quadrados dos resíduos originais.

## 4. Por que os erros-padrão robustos não batem exatamente?

Porque o Stata aplica uma correção de amostra finita: multiplica a variância por $\frac{G}{G-1}\cdot\frac{N-1}{N-K}$, com $G = 716$ trabalhadoras, $N = 3.580$ e $K = 9$. Isso aumenta o erro-padrão em cerca de 0,18%. O padrão do `plm` (`type = "HC0"`) não tem essa correção. Com `type = "sss"` (Stata small sample), o R reproduz o Stata até a última casa. Com 716 grupos a diferença é irrelevante, mas com poucos grupos poderia mudar conclusões.

## 5. Como você descobriu o problema no `phtest(method = "aux")`?

Comparando com o Stata. O Hausman robusto pela regressão de Mundlak deu 17,26 no Stata. Fiz a mesma conta à mão no R e obtive 17,35 (HC0) e 17,26 com a correção do Stata. A função pronta do `plm` deu 55,0. Ao abrir o código, vi que ela localiza os coeficientes a testar pela linha `range <- (nvars + 2L):(nvars * 2L + 1L)`, que supõe que o modelo de EA tem o mesmo número de regressoras que o de EF. Como `educ` e `black` entram só no EA, a função testa um bloco deslocado, que mistura `south` e `union` com parte dos termos *within*. Retirando `educ` e `black`, a função e o Mundlak dão o mesmo valor (30,46). A conclusão de rejeitar não muda, mas o valor 55 não é o teste correto.

## 6. Por que usar a versão de Mundlak em vez do Hausman convencional?

O Hausman convencional usa $V_{EF} - V_{EA}$ como variância da diferença, o que só vale se o EA for eficiente, ou seja, se os erros idiossincráticos forem homocedásticos e sem correlação serial. Em salários observados ao longo de vários anos, isso é pouco provável. A regressão de Mundlak inclui as médias individuais das variáveis que mudam no tempo e testa se elas são conjuntamente zero, com erros-padrão agrupados por pessoa. Ela não depende da eficiência do EA. Aqui, as duas versões rejeitam (20,73 e 17,26).

## 7. Os resultados dependem do método usado para estimar as variâncias?

Pouco. Testei Swamy–Arora, Amemiya, Wallace–Hussain, Nerlove e máxima verossimilhança. O $\hat\alpha$ varia de 0,74 a 0,81, mas o retorno da educação fica em torno de 7,3% e o coeficiente de `union` entre 0,074 e 0,081. A máxima verossimilhança no R (`nlme::lme`) e no Stata (`xtreg, mle`) dá o mesmo log-verossimilhança, -206,83.

## Se perguntarem algo mais técnico

- **Por que o Stata usa χ̄² no teste LM?** Porque a hipótese $\sigma_u^2 = 0$ está na fronteira do espaço de parâmetros (variância não pode ser negativa). A distribuição sob $H_0$ é a mistura $\frac{1}{2}\chi^2_0 + \frac{1}{2}\chi^2_1$, e o valor-p é metade do bilateral. O valor da estatística (3.859) é o mesmo no R.
- **O que fazem `sigmamore` e `sigmaless`?** Usam a mesma estimativa de $\sigma_e^2$ (do EA ou do EF) nas duas matrizes de covariância, o que garante que $V_{EF} - V_{EA}$ seja positiva definida. O resultado vai de 20,73 para 20,35 e 20,44.
- **Por que o EA usa estatística z e não t?** Porque é um FGLS: as propriedades conhecidas são assintóticas, e os dois programas usam a normal para inferência.
- **Em painel desbalanceado, R e Stata dariam o mesmo $\hat\alpha$?** Não necessariamente. Com $T_i$ diferente entre indivíduos, o $\hat\alpha$ passa a variar por pessoa e as implementações de Swamy–Arora diferem em ajustes de graus de liberdade. Aqui o painel é balanceado ($T = 5$ para todas), o que explica a coincidência exata.
- **Por que só 4% das mulheres mudam de região importa?** Porque o EF identifica o coeficiente de `south` só com quem muda. Com tão poucos casos, a estimativa EF é imprecisa (EP de 0,036 contra 0,022 no EA).
