# Modelo: tanque cilíndrico horizontal de LH₂ con calor conjugado y cambio de fase

Proyecto individual IIQ3843 · P20 · Miguel Searle

Este documento describe el modelo **final** (fases F5 y F6): un tanque 3D completo con pared sólida y calor conjugado. La construcción paso a paso y los cambios de foco están en `README.md`.

---

## 1. Descripción del modelo físico

### 1.1 Sistema

El sistema es un tanque cilíndrico **horizontal** y **cerrado**: no tiene venteo ni entradas o salidas de masa. Contiene H₂ líquido (LH₂, subíndice l) y H₂ vapor (GH₂, subíndice v) en equilibrio inicial.

| Elemento | Valor en el modelo |
|---|---|
| Geometría interior | Cilindro de D = 3,0 m y L = 7,5 m, eje horizontal (x), **cabezales planos** |
| Volumen de fluido | ≈ 53 m³ (el diseño de referencia de 60 m³ tiene cabezales elipsoidales 2:1; ver supuesto S4) |
| Pared | Acero inoxidable SS304, e = 21 mm, en el manto y en ambos cabezales planos |
| Estado inicial | Saturado, isotérmico y en reposo: p₀ = 882 kPa, T₀ = T_sat(p₀) = 30,537 K |
| Densidades iniciales | ρ_l = 51,3 kg/m³ (LH₂), ρ_v = 12,2 kg/m³ (GH₂) |
| Niveles de llenado (en volumen) | 35 % (1357 kg de H₂), 50 % (1682 kg) y 80 % (2311 kg) |
| Entrada de calor | Flujo uniforme q = 1 W/m² en toda la cara exterior de la pared: Q̇ ≈ 86,6 W |
| Gravedad | g = 9,81 m/s² en −z, perpendicular al eje del tanque |
| Ventana simulada | 300 s |

El estado inicial (882 kPa, 30,537 K) es el del caso tutorial del repositorio del curso (caso "Kang"). Ese caso toma como base el estanque experimental de Kang et al. (2018), que Huerta y Vesovic (2024) usaron para validar su modelo CFD de evaporación no isobárica.

### 1.2 Fenómenos considerados

1. **Conducción y almacenamiento de calor en la pared.** El calor externo atraviesa el acero por conducción, y parte queda almacenada en él como energía interna antes de llegar al fluido.
2. **Transferencia de calor conjugada pared–fluido.** El flujo que llega al fluido no se impone: resulta de resolver al mismo tiempo la conducción en el acero y la convección en el fluido. Por eso se reparte de forma no uniforme entre la zona de la pared mojada por el LH₂ y la zona en contacto con el GH₂.
3. **Corrientes convectivas turbulentas en ambas fases.** El fluido junto a la pared se calienta, pierde densidad y sube; en el centro desciende débilmente. En el líquido, el número de Rayleigh con ΔT = 0,01 K y L = 1,5 m ya es Ra ≈ 4 × 10¹², muy por sobre la transición a turbulencia (~10⁹).
4. **Estratificación térmica.** El fluido caliente se acumula bajo la interfase L/V y en la parte alta del GH₂.
5. **Cambio de fase en la interfase L/V (ṁ_evap).** Hay evaporación (ṁ_evap > 0) donde el LH₂ junto a la interfase supera T_sat(p), y condensación (ṁ_evap < 0) donde el GH₂ queda bajo T_sat(p).
6. **Autopresurización.** El GH₂ recibe masa por evaporación y se calienta, y como el volumen del tanque es fijo, la presión sube. El trabajo de compresión del GH₂ entra en su balance de energía.
7. **Dilatación térmica del LH₂.** ρ_l depende de T, así que el LH₂ que se calienta se expande y comprime el GH₂.


### 1.3 Supuestos y su justificación

| # | Supuesto | Justificación |
|---|---|---|
| S1 | Tanque cerrado, sin venteo | El observable es la autopresurización p(t). Es además el escenario crítico de seguridad: un tanque que no puede ventear (Lodhi & Mires, 1989). |
| S2 | Estado inicial saturado, isotérmico y en reposo | Aísla la respuesta a la entrada de calor, sin estratificación ni flujo previos. Es el estado del caso tutorial verificado. |
| S3 | Aislación no mallada; flujo externo uniforme q = 1 W/m² | El flujo uniforme se impone **fuera** del acero, así que el flujo que llega al fluido sí queda resuelto. |
| S4 | Cabezales planos | Simplifican la malla estructurada multirregión. El volumen modelado baja de 60 a ≈ 53 m³. |
| S5 | Propiedades del acero constantes, evaluadas a ~30 K: κ_s = 3,2 W/(m·K), c_p,s = 32 J/(kg·K), ρ_s = 7900 kg/m³ | La pared se calienta menos de 0,08 K en 300 s, así que sus propiedades no cambian. Los valores a temperatura ambiente (16,2 y 500) sobrestiman 15 veces la capacidad calorífica (NIST, s. f.). |
| S6 | GH₂ como gas real mediante un ajuste `rPolynomial` de Peng–Robinson; LH₂ con ρ_l función solo de T | Con Z ≈ 0,57, el gas ideal subestimaría ρ_v en 43 %. El ajuste reproduce Peng–Robinson (Peng & Robinson, 1976) con un error máximo de 1,46 % en 882–910 kPa y 30,5–34 K, y evita el error de `PengRobinsonGas::psi()` de OpenFOAM v2506 (ver `README.md`, Cambio 1). El LH₂ es casi incompresible frente a la presión (ψ_l = 0), pero se dilata con la temperatura. |
| S7 | c_p, μ y κ constantes en cada fase | En 300 s la temperatura del fluido cambia menos de 1 K. Los valores del GH₂ se tomaron de CoolProp (Bell et al., 2014) en el estado inicial; los del LH₂ vienen del caso tutorial. |
| S8 | Turbulencia modelada con RANS k–ω SST | Ra ≈ 4 × 10¹² en el LH₂ (sección 1.2): el flujo junto a la pared es turbulento y un cálculo laminar subestimaría el transporte de calor. El SST (Menter et al., 2003) es el modelo de dos ecuaciones disponible en el solver. |
| S9 | Sin radiación | Todas las superficies interiores están a ~31 K con diferencias de décimas de kelvin. El intercambio neto (≈ 4σ_SB T³ ΔT) es del orden de 10⁻³ W/m², despreciable frente a 1 W/m². |

### 1.4 Limitaciones

- **Malla:** el fluido tiene 11.520 celdas en ≈ 53 m³, demasiado gruesa para resolver la capa límite térmica. No se hizo un estudio de independencia de malla.
- **Ventana de tiempo:** 300 s es un transiente de arranque. La pared todavía almacena buena parte del calor entrante, así que las tasas no deben extrapolarse al boil-off diario en régimen permanente.
- **Geometría:** cabezales planos en vez de elipsoidales (S4).

---

## 2. Esquema físico

![Esquema físico del tanque horizontal](figs/esquema_fisico.png)

**Figura 1.** Esquema del tanque horizontal cerrado al 50 % de llenado, con los flujos principales de energía, masa y momentum. A la izquierda, el corte transversal (plano y–z); a la derecha, el corte longitudinal (plano x–z). El espesor de la pared está dibujado fuera de escala y las cotas D y L son interiores.

**Regiones.** El tanque tiene un diámetro interior D = 3,0 m y un largo L = 7,5 m, con cabezales planos en ambos extremos. La pared es de acero SS304, de espesor e = 21 mm, y corresponde a la región sólida Ω_s del modelo. El interior es la región fluida Ω_f: el H₂ líquido (LH₂) ocupa la parte inferior y el H₂ vapor (GH₂) la superior, separados por la interfase L/V. La gravedad **g** actúa hacia abajo, perpendicular al eje del tanque.

**Energía (flechas rojas).** El calor entra por toda la cara exterior de la pared, en el manto y en los cabezales, con un flujo uniforme q = 1 W/m². Atraviesa el acero por conducción, y parte queda almacenada en él antes de llegar al fluido. En la cara interior el calor se reparte entre la zona mojada por el LH₂ y la zona en contacto con el GH₂.

**Momentum (flechas verdes).** El fluido que se calienta junto a la pared pierde densidad y sube; luego avanza bajo la interfase L/V (en el LH₂) o bajo el techo del tanque (en el GH₂). En el centro desciende débilmente (líneas discontinuas). Así se forman corrientes convectivas separadas en cada fase. En el corte transversal las celdas se cierran en el plano de la sección; en el longitudinal, a lo largo del eje, subiendo junto a los cabezales.

**Masa (flecha azul).** El tanque es cerrado, así que la masa total es constante y el único flujo de masa ocurre en la interfase L/V: la tasa de evaporación ṁ_evap transfiere masa del LH₂ al GH₂.

> **Declaración de uso de IA.** Se utilizó Claude Opus 5.5 el 9 de diciembre para generar la figura del esquema del tanque horizontal. Se le entregó los parámetros y datos que se querían representar en la figura para que se pudiera construir el esquema de forma correcta y detallada con los datos previos del proyecto. 

---

## 3. Descripción del modelo matemático

El dominio tiene dos regiones acopladas. El **fluido** (Ω_f) contiene LH₂ y GH₂, resueltos como una sola mezcla con el método Volume of Fluid (VOF; Hirt & Nichols, 1981). El **sólido** (Ω_s) es la pared de acero SS304. Las ecuaciones se resuelven por volúmenes finitos con el solver `chtMultiRegionCompressibleInterFoam`.

### 3.1 Variables de la mezcla

La fracción de volumen de LH₂ α_l vale 1 en el LH₂, 0 en el GH₂ y un valor intermedio en las celdas cortadas por la interfase L/V; α_v = 1 − α_l. Las propiedades de la mezcla son promedios ponderados por volumen:

$$
\rho = \alpha_l\rho_l + \alpha_v\rho_v, \qquad
(\rho c_p) = \alpha_l\rho_l c_{p,l} + \alpha_v\rho_v c_{p,v}, \qquad
\mu = \alpha_l\mu_l + \alpha_v\mu_v, \qquad
\kappa = \alpha_l\kappa_l + \alpha_v\kappa_v
$$

En la ecuación de energía y en el acople con la pared se usa la conductividad efectiva, que suma al transporte molecular el transporte turbulento del modelo k–ω SST (supuesto S8):

$$
\kappa_{eff} = \kappa + \frac{c_p\,\mu_t}{Pr_t}
$$

donde μ_t es la viscosidad turbulenta que entrega el modelo y Pr_t = 0,85 es el número de Prandtl turbulento (valor por defecto de OpenFOAM).

### 3.2 Ecuaciones de conservación en el fluido (Ω_f)

**Masa de cada fase** (k = l, v):

$$
\frac{\partial(\alpha_k\rho_k)}{\partial t} + \nabla\cdot(\alpha_k\rho_k\mathbf{U}) = \dot m_k ,
\qquad \int_{\Omega_f}\left(\dot m_l + \dot m_v\right)dV = 0
$$

Los términos fuente ṁ_l y ṁ_v [kg/(m³·s)] son la tasa de evaporación ṁ_evap de la interfase L/V, redistribuida hacia el lado del LH₂ y el lado del GH₂. En evaporación (ṁ_evap > 0), ṁ_l ≤ 0 y ṁ_v ≥ 0. La suma de ambas fuentes integra a cero, así que la **masa total se conserva**.


### 3.3 Ecuación en el sólido (Ω_s)

Conducción transiente pura:

$$
\rho_s c_{p,s}\frac{\partial T_s}{\partial t} = \nabla\cdot(\kappa_s\nabla T_s)
$$

El solver la resuelve en entalpía, h_s = c_p,s (T_s − T_ref), que es equivalente con c_p,s constante.

### 3.4 Cambio de fase en la interfase

**Temperatura de saturación (Antoine):**

$$
\ln p = A + \frac{B}{T_{sat} + C}
\quad\Rightarrow\quad
T_{sat}(p) = \frac{B}{\ln p - A} - C
$$

con p en Pa, A = 19,67131, B = −228,86545 K y C = 7,726 K. Con p₀ = 882 kPa, T_sat = 30,537 K, igual a la temperatura inicial T₀.


### 3.5 Ecuaciones del modelamiento del fluido

**GH₂** (`rPolynomial`, ajustado a Peng–Robinson; supuesto S6):

$$
\frac{1}{\rho_v} = C_0 + C_1T - C_3\,p, \qquad \psi_v = \left(\frac{\partial\rho_v}{\partial p}\right)_T = \rho_v^2C_3,
\qquad h_v = h_{ref,v} + c_{p,v}(T - T_{ref})
$$

con C₀ = −4,0046 × 10⁻² m³/kg, C₁ = 9,6596 × 10⁻³ m³/(kg·K), C₃ = 1,9621 × 10⁻⁷ m³/(kg·Pa), h_ref,v = 266.841,7 J/kg y T_ref = 30,53712 K. En (p₀, T₀): ρ_v = 12,214 kg/m³.

**LH₂** (`icoPolynomial`):

$$
\rho_l(T) = \sum_{j=0}^{4} b_j T^j, \qquad \psi_l = 0, \qquad h_l = c_{p,l}(T - T_{ref})
$$

con b = (−1234,33; 212,502; −12,8054; 0,339612; −0,0033731) en unidades SI. En T₀: ρ_l = 51,34 kg/m³, con un coeficiente de dilatación β_l = −(1/ρ_l)(∂ρ_l/∂T) = 0,072 K⁻¹.

**Propiedades de transporte y capacidad calorífica** (constantes):

| Propiedad | LH₂ | GH₂ | Pared SS304 |
|---|---|---|---|
| c_p [J/(kg·K)] | 32.406 | 40.200 | 32 |
| μ [Pa·s] | 5,837 × 10⁻⁶ | 1,842 × 10⁻⁶ | — |
| κ [W/(m·K)] | 0,0924 | 0,0427 | 3,2 |
| ρ [kg/m³] | ρ_l(T) | ρ_v(p, T) | 7900 |


### 3.6 Condiciones de borde y de interfase

| Frontera | Temperatura | Velocidad y fase | Presión y turbulencia |
|---|---|---|---|
| Cara exterior de la pared SS304 | κ_s ∇T_s·**n** = q = 1 W/m² (**n** normal exterior) | — | — |
| Cara interior de la pared (contacto fluido–pared) | T = T_s y κ_eff ∂T/∂n = κ_s ∂T_s/∂n (continuidad de temperatura y de flujo) | **U** = 0 (no deslizamiento); ∂α_l/∂n = 0 | ∂p_rgh/∂n consistente con el flujo nulo; funciones de pared para k y ω |

Las condiciones en la cara interior son las que acoplan las dos regiones: el flujo κ_s ∂T_s/∂n evaluado en la zona mojada por el LH₂ y en la zona en contacto con el GH₂ es el calor que realmente llega a cada fase.

### 3.7 Condiciones iniciales

- **U** = 0 y T = T_s = T₀ = 30,53712 K en todo el dominio.
- α_l = 1 bajo la altura de la interfase L/V z_int y α_l = 0 sobre ella. Con el centro del tanque en z = 0: z_int = −0,357 m (35 %), 0 m (50 %) y +0,738 m (80 %). Las alturas se calcularon con la fórmula del segmento circular.
- Presión hidrostática en cada fase en torno a p₀ = 882 kPa: p = p₀ − ρ_k g (z − z_int).

### 3.8 Balances globales usados para verificar

Al integrar las ecuaciones sobre todo el tanque se obtienen los dos balances que cada corrida verifica (`run_check.py`):

$$
\frac{d}{dt}\int_{\Omega_f}\rho\,dV = 0
$$

$$
\frac{d}{dt}\left[\int_{\Omega_f}\left(\alpha_l\rho_l h_l + \alpha_v\rho_v h_v\right)dV + \int_{\Omega_s}\rho_s h_s\,dV\right]
= \underbrace{\oint_{\text{pared ext.}} q\,dA}_{\dot Q\,\approx\,86{,}6\ \mathrm{W}} + \int_{\Omega_f}\alpha_v\frac{Dp}{Dt}\,dV
$$

En las corridas finales, la deriva relativa de masa fue ≤ 1,1 × 10⁻⁶ y el error del balance de energía fue ≤ 0,41 %.

## 4. Métodos numéricos

### 4.1 Código base

Las ecuaciones de la sección 3 se resuelven con el solver **`chtMultiRegionCompressibleInterFoam`** del repositorio del curso, compilado sobre **OpenFOAM v2506** (OpenCFD, 2025). Este solver combina dos solvers estándar de OpenFOAM:

- `chtMultiRegionFoam`, que aporta la estructura multirregión y el acople térmico entre el fluido y el sólido.
- `compressibleInterFoam`, que aporta el VOF compresible de dos fases.

A eso se agregan el modelo de cambio de fase interfacial del propio repositorio (`interfacialFourierPhaseChange`) y los modelos de saturación de OpenFOAM (Antoine).

**En este proyecto no se modificó el código fuente del solver.** Todos los cambios se hicieron en los archivos de entrada de los casos: geometría y malla, propiedades termofísicas, condiciones de borde e iniciales (sección 4.3).

### 4.2 Cómo se resuelven las ecuaciones

**División del dominio.** El tanque se divide en pequeñas celdas (17.024 en total: 11.520 en el fluido y 5.504 en la pared SS304). En cada celda las ecuaciones se escriben como balances de lo que entra y sale por sus caras; este es el método de volúmenes finitos que usa OpenFOAM. El tiempo avanza en pasos pequeños (Δt), y en cada paso se calcula el nuevo estado a partir del anterior.

**Orden de solución en cada paso de tiempo.** Las ecuaciones no se resuelven todas juntas, sino una tras otra, y el ciclo se repite hasta que quedan consistentes entre sí:

1. **Fracción de LH₂ (α_l):** se mueve la interfase L/V con el flujo. El método mantiene la interfase nítida y no permite valores de α_l fuera de 0 a 1.
2. **Velocidad (U):** se calcula con las fuerzas de flotación, que mueven las corrientes convectivas.
3. **Temperatura (T):** se calcula el calentamiento del fluido, y con esa temperatura se obtiene cuánto LH₂ se evapora o cuánto GH₂ se condensa en la interfase L/V (ṁ_evap).
4. **Presión (p):** se corrige varias veces por paso (4 correcciones) hasta que la masa se conserve en cada celda. Como el tanque es cerrado, esta corrección se hace con una tolerancia muy estricta: cualquier error que quede se traduce en masa que aparece o desaparece.
5. **Pared SS304:** se resuelve la conducción de calor en el acero.

Este ciclo se hace dos veces por paso de tiempo, para que el fluido y la pared intercambien temperatura y flujo de calor y queden acoplados.

**Tamaño del paso de tiempo.** Δt se ajusta solo durante la corrida para que en un paso el fluido y la interfase L/V no avancen más de media celda. Además se limita a un máximo de 0,01 s, para evitar oscilaciones artificiales de la interfase.

### 4.3 Implementación numérica de la modificación

La modificación (adaptar el caso a un tanque horizontal con calor conjugado) se hizo en tres partes, todas sobre los archivos de entrada:

1. **Geometría y malla.** El tutorial es una cuña axisimétrica de un tanque vertical, que no sirve para un cilindro horizontal. Se escribieron generadores propios de `blockMeshDict` en Python (`scripts/`):
   - Una sección circular con topología *butterfly* (O-grid), para evitar celdas degeneradas en el centro del círculo.
   - Un anillo de 21 mm para la pared SS304.
   - Una rebanada 3D y, finalmente, el tanque completo con cabezales planos.

   Las regiones se separaron con `splitMeshRegions`. La interfase L/V inicial se ubicó a la altura calculada con la fórmula del segmento circular, y se impuso con `setFields` y `setExprFields`. La calidad de la malla final se verificó con `checkMesh`: no ortogonalidad máxima de 32,7° y *skewness* máxima de 1,17.
2. **Ecuación de estado del GH₂.** Se reemplazó `PengRobinsonGas` por `rPolynomial`, cuyos coeficientes se obtuvieron con el script `scripts/fit_rpolynomial_h2.py`. El ajuste se ancló exactamente en (p₀, T₀) y se fijaron C₂ = C₄ = 0, lo que garantiza ψ_v > 0 en todo el rango. El calor latente se ajustó con la entalpía de referencia de `hPolynomial`.
3. **Propiedades de la pared SS304.** Se cambiaron κ_s y c_p,s a sus valores a ~30 K (supuesto S5).

Cada fase de la construcción (ver `README.md`) se verificó con un script `run_check.py`. El script revisa que la corrida termine sin errores, que la masa se conserve, que no haya saltos de presión espurios y que el balance de energía del fluido y el sólido cierre con un error menor que 1 %.

### 4.4 Problemas de estabilidad y precisión

| Problema | Causa | Solución |
|---|---|---|
| **Salto espurio de presión de +98 kPa** en menos de 0,5 s con `PengRobinsonGas` | En OpenFOAM v2506, `PengRobinsonGas::psi()` devuelve 1/(Z R T) en vez de (∂ρ/∂p)_T, un valor 2,4 veces menor en el estado inicial. La energía actualiza ρ_v con la ecuación de estado completa y la presión lo hace con el ψ incorrecto; ese desajuste amplifica cualquier perturbación de presión ≈ 1,36 veces por paso. | **Cambio de método:** ecuación de estado `rPolynomial` ajustada a Peng–Robinson, que tiene ψ exacto. La mayor variación de presión en el primer segundo bajó a 0,17 Pa (2D) y 0,01 Pa (3D). |
| **Corrida 3D abortada a los 135 s** | Falló la convergencia de Newton–Raphson al invertir h(p, T) para obtener T con `hPolynomial` + `PengRobinsonGas`. Además, la entalpía quedaba referida a la presión estándar, con un error de +10,2 kJ/kg en h_v. | Resuelto con el mismo cambio a `rPolynomial` |
| **Balance de energía de 2,16 % en la corrida 3D corta (10 s)** | Un reajuste numérico inicial de la interfase L/V en la malla gruesa cambió la masa de GH₂ en 6,6 × 10⁻⁵ kg. Multiplicado por la entalpía del GH₂, ese cambio es ~18 J, un 2 % de los ~820 J que entran en 10 s. | No requirió cambios: en las corridas de 300 s el error bajó a ≤ 0,41 %, porque el calor acumulado es mucho mayor. |

**Costo computacional.** Con 4 núcleos, las corridas finales tomaron entre 17 y 26 s de reloj por segundo simulado, es decir, entre 1,4 y 2,2 h por cada caso de 300 s. Ese costo es la razón de la ventana de 300 s (sección 1.4).

---

## Nomenclatura

| Símbolo | Significado | Unidades |
|---|---|---|
| A, B, C | Constantes de la ecuación de Antoine | –, K, K |
| b_j | Coeficientes del polinomio de densidad del LH₂ | SI |
| C₀, C₁, C₃ | Coeficientes de `rPolynomial` del GH₂ | m³/kg, m³/(kg·K), m³/(kg·Pa) |
| c_p | Capacidad calorífica a presión constante | J/(kg·K) |
| D, L | Diámetro y largo interiores del tanque | m |
| e | Espesor de la pared SS304 | m |
| **g**, g | Aceleración de gravedad (vector y magnitud) | m/s² |
| h | Entalpía específica | J/kg |
| k, ω | Energía cinética turbulenta; tasa de disipación específica | m²/s², 1/s |
| ṁ_evap | Tasa de evaporación en la interfase L/V (< 0: condensación) | kg/(m³·s) |
| ṁ_l, ṁ_v | Fuentes de masa de cada fase (ṁ_evap redistribuida) | kg/(m³·s) |
| **n** | Vector normal a la pared | – |
| p, p_rgh | Presión; presión sin la componente hidrostática | Pa |
| Pr_t | Número de Prandtl turbulento | – |
| Q̇ | Calor total que entra por la cara exterior de la pared | W |
| q | Flujo de calor impuesto en la cara exterior de la pared | W/m² |
| Ra | Número de Rayleigh | – |
| T | Temperatura | K |
| t | Tiempo | s |
| **U** | Velocidad de la mezcla | m/s |
| x, y, z | Coordenadas: x a lo largo del eje del tanque, z vertical | m |
| z_int | Altura inicial de la interfase L/V | m |
| Z | Factor de compresibilidad del GH₂ | – |
| α_l, α_v | Fracción de volumen de LH₂ y de GH₂ | – |
| β_l | Coeficiente de dilatación térmica del LH₂ | 1/K |
| κ, κ_eff | Conductividad térmica molecular; efectiva (con turbulencia) | W/(m·K) |
| μ, μ_t | Viscosidad dinámica; viscosidad turbulenta | Pa·s |
| ρ | Densidad | kg/m³ |
| σ_SB | Constante de Stefan–Boltzmann | W/(m²·K⁴) |
| ψ | Compresibilidad isotérmica, (∂ρ/∂p)_T | s²/m² |
| Ω_f, Ω_s | Región fluida (LH₂ + GH₂) y región sólida (pared SS304) | – |

| Subíndice | Significado |
|---|---|
| l | H₂ líquido (LH₂) |
| v | H₂ vapor (GH₂) |
| s | Pared sólida (SS304) |
| k | Fase genérica (l o v) |
| 0 | Estado inicial |
| sat | Saturación |
| ref | Estado de referencia |
| evap | Evaporación en la interfase L/V |
| eff | Efectivo (molecular + turbulento) |
| t | Turbulento |


---

## Referencias

- Bell, I. H., Wronski, J., Quoilin, S., & Lemort, V. (2014). Pure and pseudo-pure fluid thermophysical property evaluation and the open-source thermophysical property library CoolProp. *Industrial & Engineering Chemistry Research, 53*(6), 2498–2508. https://doi.org/10.1021/ie4033999
- Hardt, S., & Wondra, F. (2008). Evaporation model for interfacial flows based on a continuum-field representation of the source terms. *Journal of Computational Physics, 227*(11), 5871–5895. https://doi.org/10.1016/j.jcp.2008.02.020
- Hirt, C. W., & Nichols, B. D. (1981). Volume of fluid (VOF) method for the dynamics of free boundaries. *Journal of Computational Physics, 39*(1), 201–225. https://doi.org/10.1016/0021-9991(81)90145-5
- Huerta, F., & Vesovic, V. (2024). CFD modelling of the non-isobaric evaporation of cryogenic liquids in storage tanks. *Applied Energy, 356*, 122420. https://doi.org/10.1016/j.apenergy.2023.122420
- Kang, M., Kim, J., You, H., & Chang, D. (2018). Experimental investigation of thermal stratification in cryogenic tanks. *Experimental Thermal and Fluid Science, 96*, 371–382. https://doi.org/10.1016/j.expthermflusci.2017.12.017
- Lodhi, M. A. K., & Mires, R. W. (1989). How safe is the storage of liquid hydrogen? *International Journal of Hydrogen Energy, 14*(1), 35–43. https://doi.org/10.1016/0360-3199(89)90154-7
- Menter, F. R., Kuntz, M., & Langtry, R. (2003). Ten years of industrial experience with the SST turbulence model. En K. Hanjalić, Y. Nagano & M. Tummers (Eds.), *Turbulence, Heat and Mass Transfer 4* (pp. 625–632). Begell House.
- National Institute of Standards and Technology. (s. f.). *Cryogenic material properties: 304 stainless (UNS S30400)*. NIST Cryogenics Technologies Group. https://trc.nist.gov/cryogenics/materials/304Stainless/304Stainless_rev.htm
- OpenCFD Ltd. (2025). *OpenFOAM v2506* [Software]. https://www.openfoam.com
- Peng, D.-Y., & Robinson, D. B. (1976). A new two-constant equation of state. *Industrial & Engineering Chemistry Fundamentals, 15*(1), 59–64. https://doi.org/10.1021/i160057a011
- Zuo, Z., Wu, J., & Huang, Y. (2021). Validity evaluation of popular liquid-vapor phase change models for cryogenic self-pressurization process. *International Journal of Heat and Mass Transfer, 181*, 121879. https://doi.org/10.1016/j.ijheatmasstransfer.2021.121879
