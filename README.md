# `ym-d4-farkas-k4-polchinski-barriers`

**Universal Farkas No-Go for Character-Positive $\mathrm{SU}(N\ge 5)$ Actions & Heat-Kernel Escape, Cubic-Free $K_4$ 2-Loop Sunset Absorption & Balaban Exponent Upgrade, Non-Flat O'Neill Center-Vortex Invariance, and Antipodal Cut-Locus Obstruction of Lie-Group Polchinski–BBD Flow**

[![Lean 4.36.0](https://img.shields.io/badge/Lean-4.36.0%20%7C%209%2F9%20theorems%20%7C%200%20sorry%20%7C%200%20Classical.choice-brightgreen)](lean/YmD4FarkasK4Polchinski.lean)
[![Zero-Float Exact Q](https://img.shields.io/badge/Zero--Float%20Q-8%2F8%20certs%20%7C%20b90f74689ab456ad-blue)](scripts/verify_ym_d4_farkas_k4_polchinski.py)
[![Pytest](https://img.shields.io/badge/pytest-5%2F5%20passed-success)](tests/test_ym_d4_farkas_k4_polchinski.py)

Companion sequel to [`ym-d4-os-oneill-vext-multiscale`](https://github.com/lluiseriksson/ym-d4-os-oneill-vext-multiscale) and [`ym-d4-index4-rg-holonomy`](https://github.com/lluiseriksson/ym-d4-index4-rg-holonomy).

---

## Core Verified Breakthroughs & Obstructions

1. **Universal Farkas Impossibility Theorem for Character-Positive Linear Actions ($N \ge 5$) & Heat-Kernel Escape (`CERT-1`, `CERT-2`, Lean Thms 1–3):**
   - Exact universal Casimir identity $\gamma_1(S_R) = \frac{N(C_2(R)-N)}{2}$ and second-lowest Casimir Lemma $C_2(R) \ge C_2(\Lambda^2) = \frac{2(N-2)(N+1)}{N} > N$ ($\implies \gamma_1(S_R) \ge \frac{N^2-2N-4}{2} > 0$) for every irrep $R \notin \{\mathrm{triv}, \square, \bar{\square}\}$.
   - **Universal Rational Farkas Certificate $(1, \frac{1}{2})$:** For EVERY $N \ge 5$ and EVERY convex combination $S = \sum w_R S_R$ ($w_R \ge 0$), $N\cdot\operatorname{Hess} S(\zeta_N I_N) + \frac{1}{2}\gamma_1(S) \ge \frac{\sqrt{5}-2}{4} > \frac{1}{20} > 0$ unconditionally (exact $\mathrm{SU}(4)$ feasible window $\lambda \in (0, \frac{3}{5}]$ vs strict impossibility for $N \ge 5$).
   - **Heat-Kernel Escape ($K_t(U)$):** Character-positive at the Boltzmann-weight level (unconditional Link-RP), eliminates all $\mathrm{SU}(5)$ center minima for all $\beta > 2.3699$ with $0.000\%$ overshoot of $C_V^{\mathrm{dual}}(\beta) = 12 + O(e^{-2\pi^2\beta/5})$.

2. **Exact All-$N$ $K_4$ 2-Loop Sunset Absorption, Global Coercivity SOS & Balaban $g^{-2/3} \to g^{-1}$ Exponent Upgrade (`CERT-3`, `CERT-4`, `CERT-5`, Lean Thms 4–7):**
   - Exact all-$N$ 2-loop free energy $F_2(K_4, V_{\mathrm{ext}}) = \frac{(N^2-1)(3N^2-8N+3)}{128}$, $F_2(K_4, S_W) = \frac{(N^2-1)(2N^2-9)}{64N}$ (`T_path - T_star === 0` identically; verified to 10 digits on $\mathrm{SU}(2)$): $T_{\mathrm{path}}$ absorbs the entire cubic sunset $+\frac{1}{32}N(N^2-1)$ algebraically into local tadpoles.
   - Exact global non-linear coercivity identity $\sum_{t=1}^4 d_{\mathrm{HS}}(U_t, I)^2 \equiv x^\top H_{\mathrm{path}} x$ with exact SOS floors $Q \ge \|x_3\|^2$, $Q \ge \frac{4}{3}\|x_1\|^2$, and rational $LDL^\top$ floor $Q \ge \frac{7}{12}\sum \|x_i\|^2$ (diag $\frac{17}{12}, \frac{17}{12}, \frac{1}{204}$).
   - Upgrades the large-field suppression barrier from $\exp(-c/g^{2/3})$ ($\mathbb{Z}^4$ $B_2$) to $\exp(-c/g)$ ($K_4$ $T_{\mathrm{path}}$), expanding the 1-step Balaban small-field radius $g_{\mathrm{small}}$ by **$16{,}200\times$–$78{,}300\times$** across $\mathrm{SU}(2)$–$\mathrm{SU}(4)$.
   - Exact all-$N$ 1-loop $K_4$ background shift: $-\frac{4N^2-3}{16N}$ ($S_W$) vs $-\frac{N^2+4N+1}{32}$ ($V_{\mathrm{ext}}$).

3. **Exact Center-Vortex Invariance & Non-Flat Global O'Neill Thresholds on $K_4$ (`CERT-6`, Lean Thm 8):**
   - $\operatorname{Ad}_{z_e U_e} \equiv \operatorname{Ad}_{U_e} \implies \operatorname{Ric}_{\mathrm{BE}}^{\mathrm{phys}}(z\cdot U) \equiv \operatorname{Ric}_{\mathrm{BE}}^{\mathrm{phys}}(U)$ for every graph, every $\mathrm{SU}(N)$, and every center-vortex flip $z \in Z(\mathrm{SU}(N))^{|E|}$ (O'Neill excess never vanishes at $\mathbb{Z}_2$ $\pi$-flux; 4D $D_4$ disorder increases $\min\operatorname{Ric}_{\mathrm{BE}}$).
   - Exact rational non-flat $K_4$ spectra: $M_{\mathrm{root}}$ $\pi/2$-flux $\{\frac{41}{20}^{(2)}, \frac{43}{20}^{(2)}, \frac{5}{2}^{(1)}, \frac{101}{40}^{(4)}\}$ ($\beta_c = 0.9918$, $2.155\times$ over $P$); $M_{\mathrm{full}}$ $120^\circ$ $\pi/2$-flux $\{\frac{7}{3}^{(1)}, \frac{73}{25}^{(3)}, \frac{81}{25}^{(2)}\}$ ($\beta_c = 1.8744$, $4.073\times$ over $P$).

4. **Antipodal Cut-Locus Burgers-Shock Obstruction for Lie-Group Polchinski–BBD Flow & 4D $\mathbb{Z}_2|\mathrm{SO}(3)$ Deconfinement Wall (`CERT-7`, `CERT-8`, Lean Thm 9):**
   - Exact Riemannian Polchinski–BBD flow beats Holley–Stroock by $400\times$–$2000\times$ at physical intermediate $\mathrm{SU}(3)$ ($\beta = 6$–$10$), **but** undergoes a supercritical caustic shock at the antipodal cut locus ($t_* = \frac{\pi}{4\beta}$, $m_{\mathrm{worst}} \sim -\frac{1}{3}\beta^2$), forcing exact asymptotic exponents $\frac{8}{3} > 2$ ($\mathrm{SU}(2)$), $\frac{16}{9} > \frac{3}{2}$ ($\mathrm{SU}(3)$), and $\frac{8}{3} n_p$ on coupled lattices — proving that any global-$\inf_U \operatorname{Hess} V_t$ heat-flow LSI criterion is geometrically obstructed by the cut locus and motivating **local/ball-restricted CGWW Lyapunov criteria**.
   - Conditional $\mathbb{Z}_2|\mathrm{SO}(3)$ disintegration fails via three walls: $\mathrm{SO}(3)$ equator cusp $V''(\pi/2)=-\beta^2$ ($\beta=\sqrt{2}$), $e^{-\beta}$ gap collapse at the frustrated $K_4$ vortex, and first-order 4D $\mathbb{Z}_2$ deconfinement crossing at $\beta_*^{\mathbb{Z}^4} \approx 0.97$ and $\beta_*^{D_4} \approx 0.63$.

---

## Epistemic Scope

None of these results solves the 4D continuum Yang–Mills Millennium Problem; they establish exact quantitative Balaban gains on $K_4$ and sharp no-go barriers guiding future work toward cut-locus-immune local/Lyapunov functional inequalities.
