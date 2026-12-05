# 混合ガスクラスレート水和物の相図と sI/sII 共存のグランドポテンシャル定式化（JCP スタイル改訂版・全訳）

> **注**: 本ファイルは [../MYT2026B/REVIEW.md](../../MYT2026B/REVIEW.md) の執筆指針に沿って全面推敲した英文原稿 [paper/main.tex](main.tex) と 1 対 1 に対応する日本語全訳です（本文中のダッシュ廃止、過密な名詞修飾の解消、Kihara-LJD・PR-EOS 式の明記、重複削除、基本語彙の徹底、時間表現の非時間的用法の排除を実施済み）。

**著者**: 松本 正和（Masakazu Matsumoto, `vitroid@gmail.com`）  
**所属**: 岡山大学 異分野基礎科学研究所（Research Institute for Interdisciplinary Science, Okayama University, Okayama 700-8530, Japan）

---

## 要旨（Abstract）

従来のクラスレート水和物相図は三相分解曲線のみを示しており、単相水和物の有限の組成幅や競合する結晶構造同士の間のギャップを表さない。本研究では、多成分 van der Waals–Platteeuw 理論をゲストフガシティー空間のグランドポテンシャルとして定式化し、Peng–Robinson 状態方程式および氷と液相水の自動切替と組み合わせる。この表現では、自由エネルギー最小化が単純な不等式へ帰着し、競合する構造 I 型（sI）と II 型（sII）の定圧三次元相図が直接得られる。50 atm のメタン＋エタン系では、再帰的転移によって 2 つの広い sI + sII 共存領域で橋渡しされた 3 つの単相体積が生じる。氷融点以下では、ゲスト/水比だけを変えることで単相 sI と sII の間の完全な平衡転移を駆動できる。メタン＋プロパン系では、炭化水素の凝縮によって流体組成図の広い四相プラトーが水和物組成空間の単一の鋭い頂点へ集約される。3-shell Kihara ポテンシャルおよび純 Lennard-Jones ポテンシャルを用いた 30〜100 atm の検証により、これらの三次元的特徴が頑健であることを確認した。

---

## 1. 序論（Introduction）

クラスレート水和物は、水素結合した水分子が多面体ケージを形成し、その内部に $\mathrm{CH_4}$、$\mathrm{C_2H_6}$、$\mathrm{C_3H_8}$、$\mathrm{CO_2}$ などの小分子ゲストを閉じ込めた結晶性の包接化合物である [vdwp1959, sloan2008]。空の水和物骨格は通常の氷（$I_h$）や液相水（$L_w$）より不安定であるため、結晶を安定化するにはゲスト分子がケージの大きな割合を占める必要がある。しかしケージ占有率は単一の化学量論値に固定されず、温度・圧力・ゲストの化学ポテンシャルに応じて連続的に変化する。したがって、固定された温度・圧力の下で分解境界より低温側にある単相水和物は、水リッチ（あるいは氷リッチ）な境界とガスリッチな境界の間で有限のゲスト/水比の幅をもって存在する。

この非化学量論性にもかかわらず、水和物の相挙動は多くの場合、$(P, T)$ または $(P, T, y)$ 流体組成座標における三相分解曲線（$W + H + F$）として示されてきた [parrish1972, holder1980, holder1982, john1985, sloan2008]。本論文では、$W \in \{I_h, L_w\}$ は安定な純水相、$H$ は水和物相を表し、流体状態を区別する必要がないときのゲスト流体相（気相 $V$、液体炭化水素 $L_{\mathrm{HC}}$、または超臨界流体）の総称として $F$ を用いる。気液相分離を明示的に議論する箇所では $V$ と $L_{\mathrm{HC}}$ を区別して表記する。これらの曲線は水とガスがともに過剰に存在するときに水和物が生成し始める条件を示すが、密閉容器の中で水またはガスの一方が使い切られた後に何が起きるかは示さない。初期の研究では水和物を垂直線上の化学量論化合物として扱い [kobayashi1953]、それに続く Huo ら [huo2003] の経験モデルでは単相メタン水和物に対して滑らかなドームが描かれた。モンテカルロシミュレーション [wierzchowski2006, wierzchowski2007, waage2017] と Tanaka・Yagasaki・Matsumoto の解析的統計力学理論 [tanaka2018a, tanaka2018b] によって正しい単成分相図が確立された。すなわち、水リッチ境界（$W + H$）とガスリッチ境界（$H + V$）は分解温度 $T_{\mathrm{diss}}(P)$ で鋭い尖点を作って交わり、下限境界の傾きは氷融点 $T_{\mathrm{ice}}(P)$ で急激に変化する。近年の研究ではこの枠組みが単一構造（$\mathrm{sI}$）の 2 成分 $\mathrm{CH_4} + \mathrm{CO_2}$ 水和物へ拡張され、二相・三相平衡、ゲスト置換、ゲスト間相互作用、および水相への溶解度が調べられている [tanaka2023a, tanaka2023b, tanaka2024a, tanaka2024b]。Yagasaki・Matsumoto・Tanaka による最近の Perspective [yagasaki2026] はこれらの進展を総括している。

混合ガス系では、ゲスト組成によって安定な結晶構造も決まる。$\mathrm{CH_4} + \mathrm{C_2H_6}$ 混合系では、純 $\mathrm{CH_4}$ も純 $\mathrm{C_2H_6}$ も立方構造 I 型（$\mathrm{sI}$）を形成するが、中間組成の混合物は立方構造 II 型（$\mathrm{sII}$）を安定化させた後、高エタン分率で再び $\mathrm{sI}$ に戻る [subramanian2000a, subramanian2000b, ballard2000a, ballard2000b, ballard2001, ballard2002]。$\mathrm{CH_4} + \mathrm{C_3H_8}$ 混合系では、微量のプロパンでも $\mathrm{sII}$ が安定になり、炭化水素流体は気相（$V$）と液相（$L_{\mathrm{HC}}$）に容易に分離する [holder1982, ballard2001, sloan2008]。こうした多形を示す混合系を、流体中の第 2 ゲストモル分率 $y_2$ を用いた $(P, T, y_2)$ 分解曲線だけで見ると、構造転移は単なる曲線の交点にしか見えない。その表示では次の 4 つの基本的な問いが見えにくい。

1. 水和物組成と温度の空間において、単相 $\mathrm{sI}$・$\mathrm{sII}$ 水和物の三次元（3D）安定体積はどのような形をしており、それらの間の $\mathrm{sI} + \mathrm{sII}$ 二相領域はどの程度の幅をもつのか？
2. 四相不変点（$L_w + \mathrm{sI} + \mathrm{sII} + F$）より低温側で、水リッチ条件の $\mathrm{sI}/\mathrm{sII}$ 転移（$W + \mathrm{sI} + \mathrm{sII}$）と流体リッチ条件の転移（$\mathrm{sI} + \mathrm{sII} + F$）は同じ水和物組成で起こるのか？ もし両者が異なるならば、温度・圧力・ゲスト比を固定した密閉容器の中で水/ガス比だけを変えることで、平衡 $\mathrm{sII}$ を平衡 $\mathrm{sI}$ へ転換できるのか？
3. 炭化水素流体が気液凝縮（$V + L_{\mathrm{HC}}$）を起こすと、$(y_2, T)$ 分解曲線には広い水平プラトーが生じる。このプラトーは 3D 水和物組成相図の内部ではどのような幾何学的特徴を作るのか？
4. これらの 3D 相図の特徴は、ケージポテンシャルモデル、圧力、あるいは流体状態方程式の選び方に依存するのか？

本研究では、有効ゲストフガシティー空間における van der Waals–Platteeuw（vdWP）理論のグランドポテンシャル定式化を用いて、これら 4 つの問いに答える。単成分系の解析（第 3 節）は、枠組みを分かりやすく導入するため、Tanaka ら [tanaka2018a, tanaka2018b] の共通接線による再定式化として明示的に位置づける。本研究の新しい貢献は、氷および液相水領域にわたる競合 $\mathrm{sI}$・$\mathrm{sII}$ 水和物の厳密な 3D 定圧相図（第 4・5 節）、ゲスト/水比のみによって駆動される構造転移の実証、水和物組成空間における炭化水素凝縮の幾何学的解析、およびモデルと圧力に対する感度検証（第 6 節）である。

---

## 2. 熱力学的定式化（Thermodynamic Formulation）

### 2.1 $T_{\mathrm{ice}}(P)$ をまたぐ単成分系の共存境界

固定温度 $T$・圧力 $P$ における水（$w$）と 1 成分ゲスト（$g$）の 2 成分系（$C = 2$）を考える。ギブズの相律より、$(T, P)$ 固定時の自由度は $F_{T,P} = 2 - \Pi$（$\Pi$ は共存相数）である。したがって三相平衡（$W + H + V$、$\Pi = 3$；$W \in \{I_h, L_w\}$ は安定な純水相）は 1 本の分解曲線 $T = T_{\mathrm{diss}}(P)$ 上に限られる。$T < T_{\mathrm{diss}}(P)$ で密閉容器内の全体ゲスト/水モル比 $r_{\mathrm{tot}} = N_g^{\mathrm{tot}} / N_w^{\mathrm{tot}}$ を増加させると、系は次の 3 つの平衡領域を順にたどる。

1. **水リッチまたは氷リッチ領域（$W + H$、$0 < r_{\mathrm{tot}} < r_{\min}$）**: 余剰の氷または液相水が組成 $r_{\min}(T, P)$ の水和物と共存し、自由気相は存在しない。
2. **単相水和物（$H$、$r_{\min} \le r_{\mathrm{tot}} \le r_{\max}$）**: 水和物相のみが存在し、ケージ占有率が $r_{\mathrm{tot}}$ に合わせて連続的に調整される。
3. **ガスリッチ領域（$H + V$、$r_{\mathrm{tot}} > r_{\max}$）**: 組成 $r_{\max}(T, P)$ の水和物が余剰のゲスト気相と共存し、純水相や氷相は残らない。

標準的な vdWP 近似に従い、炭化水素ゲストの水への微量溶解（$a_w = 1$）および圧縮気相中の微量水蒸気（$y_g = 1$）は無視する。

構造 $\alpha$ の単位胞あたりの水分子数を $N_w^\alpha$、$i$ 種ケージの個数を $N_i^\alpha$ とし、$\alpha_i = N_i^\alpha / N_w^\alpha$ とおく。構造 $\mathrm{sI}$ では $N_w = 46,\; \alpha_{12} = 2/46,\; \alpha_{14} = 6/46$ であり、構造 $\mathrm{sII}$ では $N_w = 136,\; \alpha_{12} = 16/136,\; \alpha_{16} = 8/136$ である。ゲスト化学ポテンシャルを $\mu_g$ とし、$\beta = 1/(RT)$ を用いて有効ゲストフガシティー $f_g^* = k_{\mathrm{B}} T \exp(\beta \mu_g)$ を定義する。自由気相が存在しない状態でも、$f_g^*$ は水和物内部の $\mu_g$ を表す明確な内部変数である。単一ゲストのケージ自由エネルギー $f_i^\alpha(T)$ に対して Langmuir 定数は $C_i^\alpha(T) = (k_{\mathrm{B}} T)^{-1} \exp[-\beta f_i^\alpha(T)]$ となる。vdWP 理論 [vdwp1959] によれば、ケージ占有率 $\theta_i^\alpha$ と水和物中の水の化学ポテンシャル $\mu_w^\alpha$ は次式で与えられる。

$$\theta_i^\alpha(T, f_g^*) = \frac{C_i^\alpha(T)\, f_g^*}{1 + C_i^\alpha(T)\, f_g^*}, \tag{1}$$

$$\mu_w^\alpha(T, P, f_g^*) = \mu_w^{\beta,\alpha}(T, P) - RT \sum_{i \in \alpha} \alpha_i \ln\!\left[1 + C_i^\alpha(T)\, f_g^*\right]. \tag{2}$$

ここで $\mu_w^{\beta,\alpha}(T, P)$ は空の水和物格子の化学ポテンシャルである。ゲスト/水比 $r$、ゲストモル分率 $x_g$、水和数 $n_H$ は $r = \sum_i \alpha_i \theta_i^\alpha$、$x_g = r / (1 + r)$、$n_H = 1 / r$ で与えられる。

式 (2) を定温・定圧で $\mu_g$ について微分すると、ギブズ–デュエム関係式が得られ、$r(\mu_g)$ が $\mu_g$ とともに狭義単調増加することが分かる。

$$\left(\frac{\partial \mu_w^\alpha}{\partial \mu_g}\right)_{T,P} = -r, \qquad \left(\frac{\partial r}{\partial \mu_g}\right)_{T,P} = \beta \sum_{i \in \alpha} \alpha_i \theta_i^\alpha (1 - \theta_i^\alpha) > 0. \tag{3}$$

モルギブズ自由エネルギー $g_m(x_g) = (1 - x_g)\mu_w^\alpha + x_g \mu_g$ に対して式 (3) は $\partial g_m / \partial x_g = \mu_g - \mu_w^\alpha$ および

$$\frac{\partial^2 g_m}{\partial x_g^2} = \frac{1}{(1 - x_g)^3}\left(\frac{\partial r}{\partial \mu_g}\right)_{T,P}^{-1} > 0 \tag{4}$$

をすべての $0 < x_g < x_{\mathrm{stoich}} = (\sum_i \alpha_i)/(1 + \sum_i \alpha_i)$ で与える。$g_m(x_g)$ は厳密に下に凸なので、任意の点 $x_g$ における接線 $y(x) = \mu_w^\alpha + (\mu_g - \mu_w^\alpha)x$ は切片 $y(0) = \mu_w^\alpha$ および $y(1) = \mu_g$ をもつ。したがって純水 $(0, \mu_w^W)$ および純ガス $(1, \mu_g^V)$ から共通接線を引くことにより、2 つの共存境界が一意に決まる：

$$W + H \text{（下限 } r_{\min}\text{）}: \quad \mu_w^\alpha(T, P, f_g^{\min}) = \mu_w^W(T, P), \tag{5}$$

$$H + V \text{（上限 } r_{\max}\text{）}: \quad f_g^{\max}(T, P) = f_g^V(T, P). \tag{6}$$

単相水和物が存在するための必要十分条件は $f_g^{\min}(T, P) \le f_g^V(T, P)$ である。等号は両境界が尖点で出会う $T_{\mathrm{diss}}(P)$ で成り立つ。

式 (1)–(6) は Tanaka・Yagasaki・Matsumoto [tanaka2018a, tanaka2018b] の単成分理論と数学的に等価である。彼らのゲストモル分率 $y$ は我々の $x_g$ と同一であり、文献 [tanaka2018a] の式 8, 9, 21, 23, 25 および文献 [tanaka2018b] の式 19, 22 の境界条件は式 (3)–(6) に一致する。我々の実装と文献 [tanaka2018a, tanaka2018b, tanaka2023a, yagasaki2026] の違いは次の 6 点である：(i) ルジャンドル双対性とグランドポテンシャル $\omega^\alpha(\boldsymbol{\mu}) = \mu_w^\alpha$ で平衡を定式化しており、競合構造へ直接拡張できる；(ii) 体積依存のヘルムホルツ自由エネルギー $A_c(T, V, N_w, \mathbf{n})$ を体積最小化する代わりに、圧力非依存のケージ自由エネルギー $f_i^\alpha(T)$ と明示的な体積仕事 $\Delta V_w^{\beta-W} P$ を用いる；(iii) 空格子基準ポテンシャルに経験的な Parrish–Prausnitz / Holder 相関（Model A）または TIP4P/Ice 自由エネルギー差（Model B, C）を用いる；(iv) ケージ積分に 3D 全原子積分ではなく 1-shell または 3-shell の LJD ポテンシャルを用いる；(v) 流体フガシティーに Redlich–Kwong ではなく Peng–Robinson 状態方程式 [peng1976] を用いる；(vi) 本研究の主眼は $\mathrm{sI}$ と $\mathrm{sII}$ の構造競合である。(ii) で格子の圧縮率を無視することの定量的影響および定圧格子緩和をグランドポテンシャル解法へ組み込む方法は、第 6 節で検討する。

---

### 2.2 フガシティー空間における多成分グランドポテンシャル

第 2 ゲスト成分を加えた 3 成分系（$C = 3$：水、ゲスト 1、ゲスト 2）では、ギブズの相律より定圧自由度 $F_P = 4 - \Pi$、定温・定圧自由度 $F_{T,P} = 3 - \Pi$ となる。定圧 3D 組成–温度相図 $(r_1, r_2, T)$ において、単相水和物（$\Pi = 1$）は 3D 体積を占め、等温断面では 2D 領域として現れる。二相平衡（$W + H_\alpha$、$H_\alpha + F$、$\mathrm{sI} + \mathrm{sII}$）は 2D 曲面を作り、等温断面では 1D 曲線とタイライン帯として現れる。三相平衡（$W + H_\alpha + F$、$W + \mathrm{sI} + \mathrm{sII}$、$\mathrm{sI} + \mathrm{sII} + F$、$H_\alpha + V + L_{\mathrm{HC}}$）は 1D 曲線を描き、等温断面では孤立頂点として現れる。四相平衡（$W + \mathrm{sI} + \mathrm{sII} + F$ や $W + H_\alpha + V + L_{\mathrm{HC}}$）は孤立した 0D 不変点で起こる。

複数の自由エネルギー曲面に対して組成空間 $(x_1, x_2)$ で直接共通接平面を構成するのは数値的に煩雑であり、安定領域が狭いときには収束不良を起こしやすい。変数を $f_k = k_{\mathrm{B}} T \exp(\beta\mu_k)$ で定義される有効ゲストフガシティーベクトル $\mathbf{f} = (f_1, f_2) \in \mathbb{R}_{\ge 0}^2$ に変換すると、この困難は完全に解消され、純成分極限（$f_k = 0$）も滑らかに扱える。

多成分 vdWP 理論におけるケージ $i$ へのゲスト $k \in \{1, 2\}$ の占有率、水の化学ポテンシャル、および水和物ゲスト/水比 $\mathbf{r}^\alpha = (r_1^\alpha, r_2^\alpha)$ は次式である。

$$\theta_{i,k}^\alpha(T, \mathbf{f}) = \frac{C_{i,k}^\alpha(T)\, f_k}{1 + C_{i,1}^\alpha(T)\, f_1 + C_{i,2}^\alpha(T)\, f_2}, \tag{7}$$

$$\mu_w^\alpha(T, P, \mathbf{f}) = \mu_w^{\beta,\alpha}(T, P) - RT \sum_{i \in \alpha} \alpha_i \ln\!\left[1 + C_{i,1}^\alpha(T)\, f_1 + C_{i,2}^\alpha(T)\, f_2\right], \tag{8}$$

$$r_k^\alpha(T, \mathbf{f}) = \sum_{i \in \alpha} \alpha_i \theta_{i,k}^\alpha(T, \mathbf{f}), \qquad r^\alpha = r_1^\alpha + r_2^\alpha, \qquad z_2^\alpha = \frac{r_2^\alpha}{r_1^\alpha + r_2^\alpha}. \tag{9}$$

ここで $r^\alpha$ は水和物中の全ゲスト/水モル比、$z_2^\alpha$ は包接ゲスト中の成分 2 のモル分率である。水 1 分子あたりのギブズ自由エネルギー $\tilde{g}^\alpha(\mathbf{r}) = \mu_w^\alpha + r_1\mu_1 + r_2\mu_2$ のルジャンドル変換は水 1 分子あたりのグランドポテンシャルであり、$\mu_w^\alpha$ に等しい。

$$\omega^\alpha(T, P, \mu_1, \mu_2) \equiv \min_{\mathbf{r}} \left[\tilde{g}^\alpha(\mathbf{r}) - r_1 \mu_1 - r_2 \mu_2\right] = \mu_w^\alpha(T, P, \mu_1, \mu_2). \tag{10}$$

その 1 階および 2 階微分は次を満たす。

$$\frac{\partial \mu_w^\alpha}{\partial \mu_k} = -r_k^\alpha, \qquad -\frac{\partial^2 \mu_w^\alpha}{\partial \mu_k \partial \mu_l} = \frac{\partial r_k^\alpha}{\partial \mu_l} = \beta \sum_{i \in \alpha} \alpha_i \left(\theta_{i,k}^\alpha \delta_{kl} - \theta_{i,k}^\alpha \theta_{i,l}^\alpha\right) \succ 0. \tag{11}$$

この $2 \times 2$ 行列はすべての $f_1, f_2 > 0$ で厳密に正定値であるため、各構造の自由エネルギー曲面 $g_m^\alpha(x_1, x_2)$ は厳密に下に凸である。ルジャンドル双対性により、$\{W, \mathrm{sI}, \mathrm{sII}, F\}$ のすべての組み合わせにわたる大域ギブズ自由エネルギー最小化は、流体安定境界 $\mathcal{C}_F(T, P)$ の内側の各点 $\mathbf{f}$ において $\{W, \mathrm{sI}, \mathrm{sII}\}$ の中で最小のスカラー値 $\mu_w$ をもつ相を選ぶことと等価である。

融点 $T_{\mathrm{ice}}(P)$ をまたいで氷（$I_h$）と液相水（$L_w$）を自動的に切り替えるため、安定な純水相 $W$ がより低い化学ポテンシャル $\mu_w^W(T, P) = \min(\mu_w^L, \mu_w^{\mathrm{ice}})$ をもつことを用いる。これを $\mu_w^{\beta,\alpha}$ から引くと次式を得る。

$$\Delta\mu_w^{\beta,\alpha - W}(T, P) = \mu_w^{\beta,\alpha}(T, P) - \mu_w^W(T, P) = \max\!\left[\Delta\mu_w^{\beta,\alpha - L}(T, P),\; \Delta\mu_w^{\beta,\alpha - \mathrm{ice}}(T, P)\right]. \tag{12}$$

液相水枝および氷枝は $T_0 = 273.15\,\mathrm{K}$ からの Parrish–Prausnitz / Holder 積分 [parrish1972, holder1980] に従う：

$$\frac{\Delta\mu_w^{\beta,\alpha - L}(T, P)}{RT} = \frac{\Delta\mu_0^\alpha}{R T_0} - \int_{T_0}^{T} \frac{\Delta h_0^{\beta,\alpha - \mathrm{ice}} - \Delta h_{\mathrm{fus}} + \int_{T_0}^{T'} \Delta C_p^{\beta - L}(T'')\,\mathrm{d}T''}{R T'^2}\,\mathrm{d}T' + \frac{\Delta V_w^{\beta,\alpha - L} P}{RT}, \tag{13}$$

$$\frac{\Delta\mu_w^{\beta,\alpha - \mathrm{ice}}(T, P)}{RT} = \frac{\Delta\mu_0^\alpha}{R T_0} - \frac{\Delta h_0^{\beta,\alpha - \mathrm{ice}}}{R}\left(\frac{1}{T_0} - \frac{1}{T}\right) + \frac{\Delta V_w^{\beta,\alpha - \mathrm{ice}} P}{RT}, \tag{14}$$

ここで $\Delta C_p^{\beta - L}(T) = a_{cp} + b_{cp}(T - T_0)$ である。$\Delta V_w^{\beta,\alpha - L} - \Delta V_w^{\beta,\alpha - \mathrm{ice}} = V_{\mathrm{ice}} - V_L = 1.6\,\mathrm{cm^3/mol}$ と $\Delta h_{\mathrm{fus}} = 6.008\,\mathrm{kJ/mol}$ は純水のみに依存するため、差 $\Delta\mu_w^{\beta,\alpha - L} - \Delta\mu_w^{\beta,\alpha - \mathrm{ice}} = \mu_w^{\mathrm{ice}} - \mu_w^L$ からは $\Delta\mu_0^\alpha$ と $\Delta h_0^{\beta,\alpha - \mathrm{ice}}$ が恒等的に相殺される。したがって式 (12) は構造非依存の単一の融点 $T_{\mathrm{ice}}(P)$ で $I_h$ と $L_w$ を切り替える。$P = 50.0\,\mathrm{atm}$（$5.0663\,\mathrm{MPa}$）では $T_{\mathrm{ice}} = 272.781\,\mathrm{K}$ となり、$273.15\,\mathrm{K}$ より $0.369\,\mathrm{K}$ 低い。

相対的な水の化学ポテンシャル $\Phi^\alpha(T, P, \mathbf{f}) \equiv \mu_w^\alpha(T, P, \mathbf{f}) - \mu_w^W(T, P) = \Delta\mu_w^{\beta,\alpha - W}(T, P) + \Delta\mu_w^{H,\alpha}(T, \mathbf{f})$ を定義すると $\Phi^W \equiv 0$ である。また原点と平衡流体曲線 $\mathcal{C}_F(T, P)$ に囲まれた領域（自由流体相が生じない領域）を $\mathcal{D}_F(T, P)$ とおく。点 $\mathbf{f}$ が安定な単相水和物 $H_\alpha$ に対応するための必要十分条件は次式である。

$$\mathbf{f} \in \mathcal{D}_F(T, P), \qquad \Phi^\alpha(T, P, \mathbf{f}) \le 0, \qquad \Phi^\alpha(T, P, \mathbf{f}) \le \Phi^{\alpha'}(T, P, \mathbf{f}) \;\; (\alpha' \ne \alpha). \tag{15}$$

式 (15) が定める領域 $\Omega_\alpha^{(f)}(T, P)$ を式 (9) で写像すると、単相ポリゴン $\Omega_\alpha^{(r)}(T, P)$ とすべての共存境界が直接得られる。

- **水リッチまたは氷リッチ境界（$W + H_\alpha$）**: 各極角レイ $(f_1, f_2) = (s\cos\theta, s\sin\theta)$ に沿って $\min(\Phi^{\mathrm{sI}}, \Phi^{\mathrm{sII}}) = 0$ を動径距離 $s_W(\theta)$ について解くと、氷または液相水に対して水和物を安定化する最小のゲストフガシティーが求まる。
- **流体リッチ境界（$H_\alpha + F$）**: $\mathcal{C}_F(T, P)$ 上で $\Phi^\alpha \le 0$ かつ $\Phi^\alpha \le \Phi^{\alpha'}$ を満たす点が、炭化水素流体と平衡共存するときの最大充填状態を与える。
- **二相構造共存（$\mathrm{sI} + \mathrm{sII}$）**: $\mathcal{D}_F$ 内で $\Phi^{\mathrm{sI}}(\mathbf{f}) = \Phi^{\mathrm{sII}}(\mathbf{f}) \le 0$ を満たす点では、両構造の水およびゲストの化学ポテンシャルが等しい。この共存曲線上の各点 $\mathbf{f}^{\mathrm{I\text{-}II}}$ は式 (9) により異なる 2 組成 $\mathbf{r}^{\mathrm{sI}}(\mathbf{f}^{\mathrm{I\text{-}II}})$ と $\mathbf{r}^{\mathrm{sII}}(\mathbf{f}^{\mathrm{I\text{-}II}})$ へ写像され、両者を結ぶ線分が厳密な $\mathrm{sI} + \mathrm{sII}$ タイラインとなる。
- **三相構造転移**: $\mathrm{sI} + \mathrm{sII}$ 曲線の 2 つの端点は、水リッチ境界上（$\Phi^{\mathrm{sI}} = \Phi^{\mathrm{sII}} = 0$、すなわち $W + \mathrm{sI} + \mathrm{sII}$）と流体リッチ境界上（$\mathbf{f} \in \mathcal{C}_F$、すなわち $\mathrm{sI} + \mathrm{sII} + F$）にある。温度を上げると両曲線は互いに近づき、四相不変点 $Q$（$W + \mathrm{sI} + \mathrm{sII} + F$）で出会う。

式 (11) はまた、固定角 $\theta = \arctan(f_2/f_1)$ に沿って $(f_1, f_2)$ 空間を水リッチ境界から流体リッチ境界へ動径方向に外向きへ動くときの $\mathrm{sI}$ と $\mathrm{sII}$ の相対安定性の変化を決める。このレイ上では両ゲストの化学ポテンシャルが等しく $\mathrm{d}\mu_1 = \mathrm{d}\mu_2 = RT\,\mathrm{d}\ln s$ だけ増加する。$\partial\Phi^\alpha/\partial\mu_k = -r_k^\alpha$ を用いると次式を得る。

$$\left(\frac{\partial (\Phi^{\mathrm{sII}} - \Phi^{\mathrm{sI}})}{\partial \ln s}\right)_{T,P,\theta} = -RT\left[(r_1^{\mathrm{sII}} + r_2^{\mathrm{sII}}) - (r_1^{\mathrm{sI}} + r_2^{\mathrm{sI}})\right] = RT\left(r^{\mathrm{sI}} - r^{\mathrm{sII}}\right). \tag{16}$$

式 (16) の物理的意味は、圧力を上げると密度の高い相が有利になるというクラウジウス–クラペイロンの規則と同じである。ここでは、ゲストの化学ポテンシャルを上げると、水 1 分子あたりより多くのゲスト分子を収容する結晶構造が有利になる。$r^{\mathrm{sI}} > r^{\mathrm{sII}}$ のときは $s$ を大きくすると $\Phi^{\mathrm{sII}} - \Phi^{\mathrm{sI}}$ がより正になり、$\mathrm{sII}$ に対して $\mathrm{sI}$ が安定化される。逆に高いケージ占有率で $r^{\mathrm{sII}} > r^{\mathrm{sI}}$ となれば、$s$ を大きくすると $\mathrm{sI}$ に対して $\mathrm{sII}$ が安定化される。

---

### 2.3 2 成分流体境界 $\mathcal{C}_F(T, P)$ と気液相分離

2 成分炭化水素流体のフガシティー $\mathbf{f}^F(T, P, y_2) = (\phi_1(1 - y_2)P,\; \phi_2 y_2 P)$ は、多成分 Peng–Robinson 状態方程式（PR-EOS）[peng1976]

$$P = \frac{RT}{v - b_m} - \frac{a_m(T)}{v(v + b_m) + b_m(v - b_m)} \tag{17}$$

を用いて計算する。混合則には標準的な $a_m = \sum_{k,l} y_k y_l \sqrt{a_k a_l}(1 - k_{kl})$（$k_{kl} = 0$）および $b_m = \sum_k y_k b_k$ を用い、$a_k(T)$ と $b_k$ は成分 $k$ の臨界温度 $T_{c,k}$、臨界圧力 $P_{c,k}$、偏心因子 $\omega_k$ から定まる [peng1976]。式 (17) が $Z = Pv/(RT) > b_m P/(RT)$ を満たす 3 つの実根をもつときは、残余モルギブズ自由エネルギー $\sum_k y_k \ln\phi_k$ が最小になる根を選ぶ。

$(T, P)$ が炭化水素混合物の気液共存領域（$V + L_{\mathrm{HC}}$）内にあるとき、単相 EOS を $y_2 \in [0, 1]$ でそのまま評価すると準安定・不安定状態のループが生じる。平衡流体境界 $\mathcal{C}_F(T, P)$ を得るため、流体の無次元モルギブズ自由エネルギー

$$\tilde{g}_F(y_2) = (1 - y_2)\ln f_1(y_2) + y_2 \ln f_2(y_2) \tag{18}$$

を $y_2 \in [0, 1]$ の密な格子上で評価し、Andrew の単調鎖アルゴリズムで下凸包を構成する。平衡気相組成 $y_2^V$ と液相組成 $y_2^L$ の間では、下凸包は傾き $\ln(f_2/f_1)$ の共通接線となる。気液平衡では両相で各成分のフガシティーが等しいため、$y_2 \in [y_2^V, y_2^L]$ に含まれるすべての全体流体組成は単一のフガシティー対 $(f_1^{\mathrm{VLE}}, f_2^{\mathrm{VLE}})$ を共有する。その結果、$(f_1, f_2)$ 平面では気液共存区間全体が、気相枝と液相枝が有限の角度で交わる $\mathcal{C}_F(T, P)$ 上の単一の鋭い内向き角へと縮退する。

---

### 2.4 分子モデルとパラメータセット

球面平均を用いる multi-shell LJD セルモデル [vdwp1959, john1985] では、各空洞 $i$ が同心の水酸素原子殻 $\{(R_{i,m}, z_{i,m})\}$（$R_{i,m}$ は殻半径、$z_{i,m}$ は配位数）に囲まれているとする。Kihara ハードコア半径 $a$、距離パラメータ $\sigma$、井戸の深さ $\varepsilon$ をもつゲスト分子と、半径 $R$・配位数 $z$ の 1 つの殻との動径変位 $r$（$0 < r < R - a$）における球面平均相互作用は

$$w_{\mathrm{Kihara}}(r; R, z, a, \sigma, \varepsilon) = 2 z \varepsilon \left[ \frac{\sigma^{12}}{R^{11} r}\left(\delta^{10} + \frac{a}{R}\delta^{11}\right) - \frac{\sigma^{6}}{R^{5} r}\left(\delta^{4} + \frac{a}{R}\delta^{5}\right) \right] \tag{19}$$

であり、ここで

$$\delta^{N}(r) = \frac{1}{N}\left[ \left(1 - \frac{r}{R} - \frac{a}{R}\right)^{-N} - \left(1 + \frac{r}{R} - \frac{a}{R}\right)^{-N} \right] \tag{20}$$

である。$r = 0$ では式 (19) は滑らかに $w_{\mathrm{Kihara}}(0) = 4 z \varepsilon \left[(\sigma/(R - a))^{12} - (\sigma/(R - a))^{6}\right]$ に帰着する。すべての殻について足し合わせると全セルポテンシャル $w_i(r) = \sum_m w_{\mathrm{Kihara}}(r; R_{i,m}, z_{i,m}, a, \sigma, \varepsilon)$ が得られ、配置ケージ自由エネルギーは

$$f_i^\alpha(T) = -\frac{1}{\beta}\ln\!\left[4\pi \int_0^{R_{\min} - a} e^{-\beta w_i(r)} r^2\,\mathrm{d}r\right] \tag{21}$$

（$R_{\min} = \min_m R_{i,m}$）で与えられる。式 (21) は 500 点格子上で指数計算の前に最小値 $w_{\min} = \min_r w_i(r)$ を括り出して数値積分するため、小ケージから立体排除される $\mathrm{C_3H_8}$ などのゲストでもオーバーフローやアンダーフローを起こさない。

第 3–5 節の主結果には 1-shell Kihara 基準（**Model A**）を用い、第 6 節で 2 つの独立なモデル（**Model B** および **Model C**）において 3D トポロジーが保存されるかを検証する。

- **Model A（1-shell Kihara）**: $\mathrm{sI}$・$\mathrm{sII}$ について Parrish–Prausnitz（1972）[parrish1972] の空格子パラメータと 1-shell 空洞半径を用い、$\mathrm{CH_4}$ と $\mathrm{C_3H_8}$ にも 1972 年の Kihara パラメータ [parrish1972] を用いる。1972 年の原 $\mathrm{C_2H_6}$ パラメータは大きい $5^{12}6^4$ ケージにおける $\mathrm{C_2H_6}$ の安定化を過小評価して実験の $\mathrm{CH_4} + \mathrm{C_2H_6}$ $\mathrm{sI} \to \mathrm{sII} \to \mathrm{sI}$ 転移を再現できないため [ballard2000a]、$\mathrm{C_2H_6}$ には調整した 1-shell パラメータ（`ETHANE_SII`: $\sigma = 3.3400\,\text{Å},\; \varepsilon/k_{\mathrm{B}} = 179.62\,\mathrm{K}$）を用いる。この組は純 $\mathrm{C_2H_6}$ の解離圧 $P_{\mathrm{diss}}(273.15\,\mathrm{K}) = 0.488\,\mathrm{MPa}$ と実験の $\mathrm{sII}$ 組成範囲 [subramanian2000a, subramanian2000b] の両方を再現する。
- **Model B（パラメータ調整を行わない 3-shell Kihara）**: GenIce [matsumoto2018genice] の `CS1`（$a_0 = 12.03\,\text{Å}$）と `CS2`（$a_0 = 17.31\,\text{Å}$）から抽出した結晶学的第 1–3 水酸素殻（1 ケージあたり $64$–$98$ 水分子）を用いる。これらに Sloan–Koh [sloan2008]・Ballard–Sloan [ballard2002] の無修正 Kihara パラメータと、TIP4P/Ice 空格子自由エネルギー差 $\Delta\mu_0^{\mathrm{sI}} - \Delta\mu_0^{\mathrm{sII}} = 0.0811\,\mathrm{kJ/mol}$ [matsumoto2022]（CSMGem の $0.0897\,\mathrm{kJ/mol}$ [ballard2002] に近い）を組み合わせる。Model B ではゲストパラメータの調整を一切行わない。
- **Model C（純 12–6 LJ、$a = 0$）**: ハードコア半径を $a = 0$ とし、Matsumoto・Tanaka [matsumoto2022] の 1-shell TIP4P/Ice 空洞半径（$R_{12} = 3.904\,\text{Å},\; R_{14} = 4.228\,\text{Å},\; R_{16} = 4.651\,\text{Å}$）と空格子差を用いる。

全構造・ゲストパラメータを表 1 および表 2 に示す。

#### 表 1: Model A, B, C の空格子基準パラメータおよび 1-shell 空洞幾何
（$\Delta h_{\mathrm{fus}} = 6.008\,\mathrm{kJ/mol},\; a_{cp} = -38.12\,\mathrm{J/(mol\cdot K)},\; b_{cp} = 0.141\,\mathrm{J/(mol\cdot K^2)},\; \Delta V_w^{\beta-\mathrm{ice}} = \Delta V_w^{\beta-L} - 1.6\,\mathrm{cm^3/mol}$。Model B では 1-shell 半径を GenIce の 3-shell 酸素サブシェル［$\mathrm{sI}: 76, 80$ 水、$\mathrm{sII}: 64, 98$ 水］に置換。）

| モデル | 構造 | $N_w$ | ケージ ($R_i\,[\text{Å}], z_i$) | $\Delta\mu_0$ [kJ/mol] | $\Delta h_0^{\beta-\mathrm{ice}}$ [kJ/mol] | $\Delta V_w^{\beta-L}$ [$\mathrm{cm^3/mol}$] |
| :--- | :---: | :---: | :--- | :---: | :---: | :---: |
| A (PP72) | $\mathrm{sI}$ | 46 | $2\times(3.95, 20),\; 6\times(4.30, 24)$ | 1.2640 | 1.1500 | 4.6 |
| A (PP72) | $\mathrm{sII}$ | 136 | $16\times(3.91, 20),\; 8\times(4.73, 28)$ | 0.8838 | 0.8080 | 5.0 |
| B (3-shell) | $\mathrm{sI}$ | 46 | GenIce `CS1` (3 shells) | 1.2970 | 1.3890 | 4.6 |
| B (3-shell) | $\mathrm{sII}$ | 136 | GenIce `CS2` (3 shells) | 1.2159 | 1.3079 | 5.0 |
| C (Pure LJ) | $\mathrm{sI}$ | 46 | $2\times(3.904, 20),\; 6\times(4.228, 24)$ | 1.2640 | 1.1500 | 4.6 |
| C (Pure LJ) | $\mathrm{sII}$ | 136 | $16\times(3.904, 20),\; 8\times(4.651, 28)$ | 1.1829 | 1.0689 | 5.0 |

#### 表 2: Model A, B, C で用いるゲストパラメータ
**(a) モデル依存のゲスト–水相互作用パラメータ（$a, \sigma, \varepsilon/k_{\mathrm{B}}$）**

| モデル | ゲスト | $a$ [Å] | $\sigma$ [Å] | $\varepsilon/k_{\mathrm{B}}$ [K] |
| :--- | :--- | :---: | :---: | :---: |
| A (PP72) | $\mathrm{CH_4}$ | 0.3834 | 3.1650 | 154.54 |
| A (ETHANE\_SII) | $\mathrm{C_2H_6}$ | 0.5651 | 3.3400 | 179.62 |
| A (PP72) | $\mathrm{C_3H_8}$ | 0.6502 | 3.4167 | 192.86 |
| B (SK08) | $\mathrm{CH_4}$ | 0.3834 | 3.1439 | 155.59 |
| B (SK08) | $\mathrm{C_2H_6}$ | 0.5651 | 3.2469 | 188.18 |
| B (SK08) | $\mathrm{C_3H_8}$ | 0.6502 | 3.3093 | 203.31 |
| C (Pure LJ) | $\mathrm{CH_4}$ | 0.0 | 3.4484 | 153.00 |
| C (Pure LJ) | $\mathrm{C_2H_6}$ | 0.0 | 3.8400 | 171.68 |

**(b) PR-EOS に用いる純物質の実験臨界定数および偏心因子（Model A, B, C 共通、標準実測値 [sloan2008]）**

| ゲスト | $T_c$ [K] | $P_c$ [MPa] | $\omega$ |
| :--- | :---: | :---: | :---: |
| $\mathrm{CH_4}$ | 190.564 | 4.5992 | 0.0115 |
| $\mathrm{C_2H_6}$ | 305.32 | 4.872 | 0.0995 |
| $\mathrm{C_3H_8}$ | 369.83 | 4.248 | 0.1523 |

---

## 3. 氷融点をまたぐ単成分メタン水和物（Single-Component Methane Hydrate Across the Ice Melting Point）

図 1 および表 3 に、$P = 50.0\,\mathrm{atm}$（$5.0663\,\mathrm{MPa}$）における単成分 $\mathrm{CH_4}$（$\mathrm{sI}$）水和物の $250\,\mathrm{K}$ から $T_{\mathrm{diss}} = 279.58\,\mathrm{K}$（$6.43\,^\circ\mathrm{C}$）までの定圧 $T$–$r$ 相図とケージ占有率を示す。

> **図 1 キャプション（[fig1_ch4_single.png](figures/fig1_ch4_single.png)）**: 氷融点 $T_{\mathrm{ice}}(P) = 272.78\,\mathrm{K}$ をまたぐ $P = 50.0\,\mathrm{atm}$（$5.066\,\mathrm{MPa}$、PR-EOS 付き Model A）における単成分 $\mathrm{CH_4}$（$\mathrm{sI}$）水和物の共存相図。(a) ゲスト/水モル比 $r = N_g/N_w$（下軸）および水和数 $n_H = 1/r$（上軸）。着色された単相領域（$H$）は左側を $I_h + H$（濃紺）および $L_w + H$（青）、右側を $H + V$（赤）で囲まれる。青の点線は $T_{\mathrm{ice}}(P)$ 以下の準安定過冷却液相境界、灰色の垂直点線は完全占有限界 $r_{\mathrm{stoich}} = 8/46 = 0.1739$ を示す。(b) 対応する $5^{12}$ 小ケージと $5^{12}6^2$ 大ケージの占有率。

#### 表 3: 単成分 $\mathrm{CH_4}$（$\mathrm{sI}$）水和物の $P = 50.0\,\mathrm{atm}$ における代表共存境界状態（Model A、PR-EOS、$T_{\mathrm{ice}} = 272.781\,\mathrm{K},\; T_{\mathrm{diss}} = 279.584\,\mathrm{K}$）

| $T$ [K] | 水相 $W$ | $f_{\min}$ [MPa] | $f_V$ [MPa] | $\theta_{12}^{\min}$ | $r_{\min}$ ($n_H^{\max}$) | $\theta_{12}^{\max}$ | $r_{\max}$ ($n_H^{\min}$) | $\Delta r = r_{\max}-r_{\min}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 250.00 | $I_h$ | 1.1887 | 4.1746 | 0.9022 | 0.16704 (5.987) | 0.9701 | 0.17185 (5.819) | 0.00481 |
| 260.00 | $I_h$ | 1.6618 | 4.2731 | 0.8902 | 0.16616 (6.018) | 0.9542 | 0.17075 (5.857) | 0.00459 |
| 270.00 | $I_h$ | 2.2652 | 4.3591 | 0.8778 | 0.16526 (6.051) | 0.9326 | 0.16922 (5.909) | 0.00396 |
| 272.78 | $I_h/L_w$ | 2.4589 | 4.3812 | 0.8744 | 0.16500 (6.061) | 0.9254 | 0.16871 (5.927) | 0.00371 |
| 273.15 | $L_w$ | 2.5399 | 4.3840 | 0.8763 | 0.16514 (6.055) | 0.9244 | 0.16864 (5.930) | 0.00350 |
| 276.00 | $L_w$ | 3.2561 | 4.4057 | 0.8901 | 0.16616 (6.018) | 0.9165 | 0.16806 (5.950) | 0.00191 |
| 278.00 | $L_w$ | 3.8694 | 4.4204 | 0.8990 | 0.16680 (5.995) | 0.9104 | 0.16764 (5.965) | 0.00083 |
| 279.58 | $L_w$ | 4.4318 | 4.4318 | 0.9055 | 0.16728 (5.978) | 0.9055 | 0.16728 (5.978) | 0.00000 |

Tanaka ら [tanaka2018a] とよく一致する 2 つの物理的特徴が見られる。第 1 に、液相水領域（$T_{\mathrm{ice}} < T < T_{\mathrm{diss}}$）では、水リッチ下限 $r_{\min}(T)$ が昇温とともに増加し、ガスリッチ上限 $r_{\max}(T)$ は減少する。両曲線は $T_{\mathrm{diss}} = 279.58\,\mathrm{K}$（$r = 0.16728,\; n_H = 5.978$）で鋭い尖点を作って交わる。図 1(b) の通り、大きい $5^{12}6^2$ ケージは安定領域全体で $97\%$ 以上埋まったままであるため、組成変化のほぼすべてが小さい $5^{12}$ ケージに由来する（$T_{\mathrm{ice}}$ で $\theta_{12}^{\min} = 0.874$ 対 $\theta_{12}^{\max} = 0.925$）。

第 2 に、下限 $r_{\min}(T)$ は $T_{\mathrm{ice}}(50\,\mathrm{atm}) = 272.78\,\mathrm{K}$ で傾きを急激に反転させ、最小値 $r_{\min} = 0.16500$（$n_H^{\max} = 6.061$）をとる。この反転は氷の融解エンタルピー $\Delta h_{\mathrm{fus}} = 6.008\,\mathrm{kJ/mol}$ に起因する。$T_{\mathrm{ice}}$ より高温側では液相水から空の水和物格子への変化が発熱的（$\Delta h_w^{\beta-L} = \Delta h_0^{\beta-\mathrm{ice}} - \Delta h_{\mathrm{fus}} = -4.858\,\mathrm{kJ/mol} < 0$）であるため、冷却すると $C_i(T)^{-1}$ の減少より速く $f_{\min}(T)$ が減少し、$r_{\min}$ が低下する。$T_{\mathrm{ice}}$ より低温側では液相水が氷に置き換わって融解エンタルピーが消える（$\Delta h_w^{\beta-\mathrm{ice}} = +1.150\,\mathrm{kJ/mol} > 0$）。そのためさらに冷却すると $C_i(T) f_{\min}(T)$ が増大し、$r_{\min}$ は再び上昇して $250\,\mathrm{K}$ で $0.16704$ に達する。一方、ガスリッチ上限 $r_{\max}(T)$ は水和物–気相平衡のみで決まるため $T_{\mathrm{ice}}(P)$ を滑らかに通過する。その結果、組成幅 $\Delta r = r_{\max} - r_{\min}$ は $T_{\mathrm{ice}}(P)$ 以下でも増加し続け、$272.78\,\mathrm{K}$ の $0.00371$ から $250\,\mathrm{K}$ の $0.00481$ へ広がる。

---

## 4. 2 成分 $\mathrm{CH_4} + \mathrm{C_2H_6}$ 系：三次元 sI/sII 共存とゲスト/水比による構造転移

### 4.1 再帰的 $\mathrm{sI} \to \mathrm{sII} \to \mathrm{sI}$ 転移と等温断面

図 2 に、$P = 50.0\,\mathrm{atm}$（Model A、PR-EOS）における $\mathrm{CH_4} + \mathrm{C_2H_6} + \mathrm{H_2O}$ 系の 2D 相挙動を示す。三相分解図［図 2(a)］では、純 $\mathrm{CH_4}$ が $\mathrm{sI}$ を形成し（$T_{\mathrm{diss}} = 279.58\,\mathrm{K}$ 対準安定 $\mathrm{sII}$ の $279.15\,\mathrm{K}$）、純 $\mathrm{C_2H_6}$ も $\mathrm{sI}$ を形成する（$T_{\mathrm{diss}} = 287.29\,\mathrm{K}$ 対 $\mathrm{sII}$ の $273.91\,\mathrm{K}$）。中間組成では、$\mathrm{C_2H_6}$ が $\mathrm{sII}$ の大きい $5^{12}6^4$ ケージによく適合し、$\mathrm{CH_4}$ が豊富な $5^{12}$ 小ケージ（水 1 分子あたり $16/136$）を占有するため、$\mathrm{sII}$ の方が $\mathrm{sI}$ より安定になる。この中間 $\mathrm{sII}$ 領域は 2 つの四相不変点（$L_w + \mathrm{sI} + \mathrm{sII} + F$）で区切られる：

- $Q_1$（$\mathrm{sI} \to \mathrm{sII}$）: $y_2 = 0.00436,\; T = 279.81\,\mathrm{K}$。水和物組成は $\mathrm{sI}$（$r_1 = 0.1634,\; r_2 = 0.0039,\; z_2 = 0.0232$）から $\mathrm{sII}$（$r_1 = 0.1512,\; r_2 = 0.0091,\; z_2 = 0.0567$）へジャンプする。
- $Q_2$（$\mathrm{sII} \to \mathrm{sI}$）: $y_2 = 0.27975,\; T = 287.00\,\mathrm{K}$。水和物組成は $\mathrm{sII}$（$r_1 = 0.0982,\; r_2 = 0.0546,\; z_2 = 0.3575$）から再び $\mathrm{sI}$（$r_1 = 0.0752,\; r_2 = 0.0905,\; z_2 = 0.5462$）へジャンプする。

高エタン側の $\mathrm{sI}$ 枝では、少量の $\mathrm{CH_4}$ が純 $\mathrm{C_2H_6}$ でほぼ空になる $5^{12}$ ケージを埋めるため、$T_{\mathrm{diss}}(y_2)$ は $y_2 \approx 0.80$ 付近で幅広い最大値 $290.10\,\mathrm{K}$ に達する。

> **図 2 キャプション（[fig2_ch4_c2h6_2d.png](figures/fig2_ch4_c2h6_2d.png)）**: $P = 50.0\,\mathrm{atm}$（Model A、PR-EOS）における 2 成分 $\mathrm{CH_4} + \mathrm{C_2H_6}$ 混合水和物の相挙動。(a) 再帰的 $\mathrm{sI} \to \mathrm{sII} \to \mathrm{sI}$ 転移、四相点 $Q_1, Q_2$、および $T_{\mathrm{ice}}(P) = 272.78\,\mathrm{K}$ を示す三相分解曲線 $T_{\mathrm{diss}}(y_2)$。(b) $T = 278.0\,\mathrm{K}$ の $(f_1, f_2)$ 空間上の安定マップ。水リッチ境界（$L_w + H$、緑）、流体境界 $\mathcal{C}_F$（$H + F$、黒）、2 本の $\mathrm{sI} + \mathrm{sII}$ 共存曲線（黒破線）、および三相端点 $L_w + \mathrm{sI} + \mathrm{sII}$（緑四角）と $\mathrm{sI} + \mathrm{sII} + F$（赤三角）を示す。$\mathcal{C}_F$ 上の $(1.81, 1.76)\,\mathrm{MPa}$ にある屈曲は炭化水素の気液平衡（$V + L_{\mathrm{HC}}$、$y_2 \in [0.644, 0.795]$）に対応する。原点 $(0, 0)$ から上側の緑四角を通る灰色点線は $f_2/f_1$ 一定の直線であり、上側の黒破線共存曲線は充填量の増加とともにこの直線より下側へずれていく。(c, d) $T = 278.0\,\mathrm{K}$（$L_w$ 領域）および $T = 260.0\,\mathrm{K}$（$I_h$ 領域）の水和物組成断面 $(r_1, r_2)$。2 つの $\mathrm{sI} + \mathrm{sII}$ タイライン帯で隔てられた 3 つの独立した単相領域を示す。

図 2(b) は $T = 278.0\,\mathrm{K}$ におけるフガシティー空間の不等式 (15) を示している。2 本の独立した $\mathrm{sI} + \mathrm{sII}$ 共存曲線（$\Phi^{\mathrm{sI}} = \Phi^{\mathrm{sII}}$、黒破線）が水リッチ境界（$L_w + H$、緑）と流体境界 $\mathcal{C}_F$（$H + F$、黒）の間の安定帯を横切り、低エタン $\mathrm{sI}$・中間 $\mathrm{sII}$・高エタン $\mathrm{sI}$ の 3 領域に分けている。外周の境界線上には 2 か所の傾きの不連続が現れる。第 1 に、黒の流体境界 $\mathcal{C}_F$ が $(f_1, f_2) = (1.81, 1.76)\,\mathrm{MPa}$ で鋭く折れ曲がるのは、$278.0\,\mathrm{K},\; 50.0\,\mathrm{atm}$ で $\mathrm{CH_4} + \mathrm{C_2H_6}$ 流体が $y_2 \in [0.644, 0.795]$ の範囲で気相と液体炭化水素相（$V + L_{\mathrm{HC}}$）に相分離するためである。共存する気液両相は同一のフガシティーをもつので、この $V + L_{\mathrm{HC}}$ 領域全体が単一の点に写像され、右側の気相枝（$y_2 \le 0.644$）と左側の液体炭化水素枝（$y_2 \ge 0.795$）がここで接続する。第 2 に、緑の水リッチ境界（$L_w + H$）は $(1.24, 0.43)\,\mathrm{MPa}$ 付近の $L_w + \mathrm{sI} + \mathrm{sII}$ 転移点（緑四角）でわずかに折れ曲がり、平衡曲線が $\mathrm{sI}$ から $\mathrm{sII}$ へ切り替わる。これらを式 (9) で $(r_1, r_2)$ 座標へ写像すると［図 2(c), (d)］、3 つの独立した単相水和物領域（$r_2 = 0$ 付近の細い $\mathrm{sI}$ 領域、大ケージ上限 $r_2 \le 8/136 = 0.0588$ で抑えられる中間 $\mathrm{sII}$ 領域、および純 $\mathrm{C_2H_6}$ の $r_2 \approx 0.130 \approx 6/46$ まで広がる $\mathrm{sI}$ 領域）が得られる。隣り合う単相領域は灰色のタイラインが渡された 2 つの広い $\mathrm{sI} + \mathrm{sII}$ 二相領域で隔てられている。$T = 278.0\,\mathrm{K}$（液相水）と $T = 260.0\,\mathrm{K}$（氷 $I_h$）を比べると、$T_{\mathrm{ice}}(P)$ 以下へ冷やすことで各単相領域の面積が増え、$\mathrm{sI} + \mathrm{sII}$ タイライン帯が $(r_1, r_2)$ 面上で斜めに傾くことが分かる。

---

### 4.2 三次元安定体積と平衡 $\mathrm{sI} + \mathrm{sII}$ 共存

$T = 250\,\mathrm{K}$ から $T_{\mathrm{ice}}(P) = 272.78\,\mathrm{K}$ を経て $T_{\max} = 290.10\,\mathrm{K}$ まで等温断面を積み上げると、図 3 に示す $(z_2, r, T)$ および $(r_1, r_2, T)$ 座標での定圧 3D 安定体積が得られる。3 つの独立した単相体積が現れる：低エタン分率の細い $\mathrm{sI}$ 体積（$z_2 \lesssim 0.026$）、中央の $\mathrm{sII}$ 体積（$0.025 \lesssim z_2 \lesssim 0.45$）、および高エタン分率でより高温まで伸びる広い $\mathrm{sI}$ 体積（$0.53 \lesssim z_2 \le 1$）である。いずれの体積でも、水リッチ境界の傾きが $T_{\mathrm{ice}}(P) = 272.78\,\mathrm{K}$（暗シアン輪郭）で不連続に変化する。より高温では各体積が上部の三相分解曲線（$L_w + H_\alpha + F$）へ細くなり、2 本の水平な四相タイライン（$Q_1, Q_2$）が二相ギャップを挟んで隣り合う $\mathrm{sI}$ と $\mathrm{sII}$ の頂上を結んでいる。

> **図 3 キャプション（[fig3_ch4_c2h6_3d.png](figures/fig3_ch4_c2h6_3d.png)）**: $P = 50.0\,\mathrm{atm}$、$T = 250\,\mathrm{K}$〜$290.1\,\mathrm{K}$ における $\mathrm{CH_4} + \mathrm{C_2H_6}$ の定圧 3D 水和物安定体積および $\mathrm{sI} + \mathrm{sII}$ 二相共存領域。(a) $(z_2, r, T)$、(b) $(r_1, r_2, T)$。3 つの独立した単相体積（$\mathrm{sI}$ 青、$\mathrm{sII}$ 橙）が 2 つの半透明な灰色の $\mathrm{sI} + \mathrm{sII}$ 共存体積で橋渡しされ、上部を三相分解曲線（$L_w + H_\alpha + F$）と水平な四相タイライン（$Q_1, Q_2$）が結ぶ。暗シアン輪郭は $T_{\mathrm{ice}}(P) = 272.78\,\mathrm{K}$ の $I_h/L_w$ 屈曲を示す。

この 3D 相図は密閉系実験における $\mathrm{sI} + \mathrm{sII}$ 共存の意味を明確にする。従来の $(P, T, y_2)$ 図では固定圧力下で $\mathrm{sI}$ と $\mathrm{sII}$ が 1 点で接しているように見えるため、$\mathrm{sI} + \mathrm{sII}$ 共存は転移途中の速度論的中間状態にすぎないと思われがちである。しかし水和物組成空間では、両構造は広い平衡 $\mathrm{sI} + \mathrm{sII}$ 共存体積（図 3 の灰色領域）で隔てられている。高エタン側では、この共存領域は $Q_2$ において $z_2 = 0.36$〜$0.55$（幅 $\Delta z_2 = 0.19$）にわたり、$T_{\mathrm{ice}}(P)$ の水リッチ側では $z_2 = 0.45$〜$0.67$（幅 $\Delta z_2 = 0.22$）へ広がる。密閉容器内の全体組成がいずれかの灰色体積内にあるとき（例えば $278\,\mathrm{K}$ で $z_2 \approx 0.45,\; r \approx 0.15$）、$\mathrm{sI}$ と $\mathrm{sII}$ の二相共存が真の平衡状態である。

---

### 4.3 $(T, P, z_2)$ 固定でゲスト/水比によって駆動される構造転移

図 2(b) では、2 本の $\mathrm{sI} + \mathrm{sII}$ 共存曲線（黒破線）のいずれも、フガシティー比 $f_2/f_1$ が一定となる原点 $(0, 0)$ を通る直線には沿っていない。上側の黒破線では、水リッチ端点 $(1.24, 0.43)\,\mathrm{MPa}$（緑四角）で $f_2/f_1 = 0.344$ であった比が、流体リッチ端点 $(3.34, 0.79)\,\mathrm{MPa}$（赤三角）では $f_2/f_1 = 0.235$ へ減少し、原点から引いた $f_2/f_1$ 一定の灰色点線より明確に下側へ外れている。$f_2 \approx 0.01\,\mathrm{MPa}$ 付近にある下側の黒破線でも、比は $(3.79, 0.0104)\,\mathrm{MPa}$ の $f_2/f_1 = 0.0027$ から $(4.40, 0.0149)\,\mathrm{MPa}$ の $0.0034$ へ増加している。このように両曲線上で $f_2/f_1$ が変化するため、$\mathrm{sI}$ と $\mathrm{sII}$ が共存する水和物組成 $z_2$ は水リッチ側と流体リッチ側で異なる。

> **図 4 キャプション（[fig4_water_ratio_transition.png](figures/fig4_water_ratio_transition.png)）**: $50.0\,\mathrm{atm}$ の $\mathrm{CH_4} + \mathrm{C_2H_6}$ 系における水リッチ（$W + \mathrm{sI} + \mathrm{sII}$、緑破線）および流体リッチ（$\mathrm{sI} + \mathrm{sII} + F$、赤実線）三相転移境界の分離と、$r$ による構造転移。(a) $(z_2, T)$ 座標の低エタン側ギャップ（$Q_1$）：$T_{\mathrm{ice}}(P)$ 以下では $z_2^* = 0.0255$ 付近で両ギャップが完全に分離する。(b) 高エタン側ギャップ（$Q_2$）：両境界間に $\Delta z_2 \approx 0.11$–$0.14$ のシフトがあり、$W + \mathrm{sI} + \mathrm{sII}$ 上に $T_{\mathrm{ice}}(P)$ での屈曲が現れる。(c) 低エタン側ギャップ付近を拡大した $T = 270\,\mathrm{K}$ の等温 $(z_2, r)$ 断面：$z_2^* = 0.0255$ 固定で垂直矢印に沿って全ゲスト/水比 $r$ のみを増やすと、平衡系列 $I_h + \mathrm{sII} \to \mathrm{sII} \to \mathrm{sI} + \mathrm{sII} \to \mathrm{sI} \to \mathrm{sI} + V$ が駆動される。

図 4 は $Q_1, Q_2$ より低温での両三相境界の推移を示し、表 4 に代表座標を挙げる。ここから 2 つの物理的効果が現れる。

第 1 に、水リッチ境界（$W + \mathrm{sI} + \mathrm{sII}$）から流体リッチ境界（$\mathrm{sI} + \mathrm{sII} + F$）へ移ると、低エタン側ギャップ（$Q_1$）は高い $z_2$ 側へ（$270\,\mathrm{K}$ で $[0.0089, 0.0248]$ から $[0.0264, 0.0645]$ へ）、高エタン側ギャップ（$Q_2$）は低い $z_2$ 側へ（$272.78\,\mathrm{K}$ で $[0.4456, 0.6682]$ から $[0.3384, 0.5316]$ へ）移動する。すなわち、ゲストの化学ポテンシャルを上げると $\mathrm{sII}$ 安定領域は両側から狭められる。この理由は式 (16) で説明できる。両ギャップ上のどの共存点でも $\mathrm{sI}$ は $\mathrm{sII}$ より高い全ゲスト/水比をもつ（$T_{\mathrm{ice}}$ において $Q_1$ 側で $r^{\mathrm{sI}} = 0.1652$ 対 $r^{\mathrm{sII}} = 0.1553$、$Q_2$ 側で $0.1561$ 対 $0.1265$）。これは $\mathrm{sI}$ が中程度のフガシティーでもほぼ満杯になる大ケージを多くもつためである（$6/46 = 0.1304$ 対 $8/136 = 0.0588$）。したがって $s$ を大きくすると常に $\mathrm{sII}$ に対して $\mathrm{sI}$ が安定化される。

第 2 に、$T_{\mathrm{ice}}(P)$ 以下の低エタン側では、このシフトが十分に大きいため氷リッチ側ギャップ（$270\,\mathrm{K}$ で $z_2 \in [0.0089, 0.0248]$）と流体リッチ側ギャップ（$z_2 \in [0.0264, 0.0645]$）が $z_2$ で重ならず、$z_2^* = 0.0255$ 付近に細い隙間が開く［図 4(a) の白色領域］。$T = 270\,\mathrm{K}$、$P = 50\,\mathrm{atm}$、ゲスト分率 $z_2^* = 0.0255$ を固定した密閉セルで、全体のゲスト/水比 $r$ のみを増やす操作を考える［図 4(c) の垂直矢印］。低い $r$（氷過剰）では系は $I_h + \mathrm{sII}$ にあり、次いで純粋な単相 $\mathrm{sII}$ に入る。さらに $r$ を増やすと斜めの $\mathrm{sI} + \mathrm{sII}$ タイライン帯を横切り、純粋な単相 $\mathrm{sI}$ を経て最終的に $\mathrm{sI} + V$（ガス過剰）に至る：

$$I_h + \mathrm{sII} \;\longrightarrow\; \mathrm{sII} \;\longrightarrow\; \mathrm{sI} + \mathrm{sII} \;\longrightarrow\; \mathrm{sI} \;\longrightarrow\; \mathrm{sI} + V.$$

したがって、同一の温度・圧力・$\mathrm{CH_4}/\mathrm{C_2H_6}$ 比であっても、氷リッチな混合物は平衡 $\mathrm{sII}$ 水和物を形成し、ガスリッチな混合物は平衡 $\mathrm{sI}$ 水和物を形成する。高エタン側［図 4(b)］でも同様に、$z_2 \in (0.34, 0.44)$ 固定で $r$ を増やすと $\mathrm{sII} \to \mathrm{sI} + \mathrm{sII}$ が、$z_2 \in (0.54, 0.66)$ 固定では $\mathrm{sI} + \mathrm{sII} \to \mathrm{sI}$ が起こる。$T_{\mathrm{ice}}(P)$ で屈曲するのは水リッチ境界（$W + \mathrm{sI} + \mathrm{sII}$）のみであり、流体リッチ境界（$\mathrm{sI} + \mathrm{sII} + F$）は $T_{\mathrm{ice}}(P)$ を滑らかに通過する。第 6 節で検討するように、高エタン側の大きな境界シフト（$r^{\mathrm{sI}} > r^{\mathrm{sII}}$）はすべてのモデルで頑健であるのに対し、低エタン側の非重複窓の向きと幅は満充填近傍での $r^{\mathrm{sI}} - r^{\mathrm{sII}}$ の符号に敏感である。

#### 表 4: $\mathrm{CH_4} + \mathrm{C_2H_6}$ 系（$50.0\,\mathrm{atm}$、Model A、PR-EOS）における水リッチ（$W + \mathrm{sI} + \mathrm{sII}$）および流体リッチ（$\mathrm{sI} + \mathrm{sII} + F$）三相構造転移の代表座標

| $T$ [K] | 三相境界 | 低エタン側ギャップ ($Q_1$): $[z_2(\mathrm{sI}), z_2(\mathrm{sII})]$ | $(r_{\mathrm{sI}}, r_{\mathrm{sII}})$ | 高エタン側ギャップ ($Q_2$): $[z_2(\mathrm{sII}), z_2(\mathrm{sI})]$ | $(r_{\mathrm{sII}}, r_{\mathrm{sI}})$ |
| :---: | :--- | :---: | :---: | :---: | :---: |
| 250.00 | $I_h + \mathrm{sI} + \mathrm{sII}$ | $[0.0073, 0.0222]$ | $(0.1670, 0.1591)$ | $[0.4208, 0.6579]$ | $(0.1346, 0.1595)$ |
| 250.00 | $\mathrm{sI} + \mathrm{sII} + F$ | $[0.0224, 0.0593]$ | $(0.1719, 0.1712)$ | $[0.3257, 0.5418]$ | $(0.1706, 0.1720)$ |
| 270.00 | $I_h + \mathrm{sI} + \mathrm{sII}$ | $[0.0089, 0.0248]$ | $(0.1652, 0.1553)$ | $[0.4423, 0.6665]$ | $(0.1275, 0.1565)$ |
| 270.00 | $\mathrm{sI} + \mathrm{sII} + F$ | $[0.0264, 0.0645]$ | $(0.1693, 0.1649)$ | $[0.3359, 0.5309]$ | $(0.1633, 0.1695)$ |
| 272.78 | $W + \mathrm{sI} + \mathrm{sII}$ | $[0.0090, 0.0248]$ | $(0.1650, 0.1548)$ | $[0.4456, 0.6682]$ | $(0.1265, 0.1561)$ |
| 272.78 | $\mathrm{sI} + \mathrm{sII} + F$ | $[0.0259, 0.0632]$ | $(0.1688, 0.1637)$ | $[0.3384, 0.5316]$ | $(0.1619, 0.1690)$ |
| 278.00 | $L_w + \mathrm{sI} + \mathrm{sII}$ | $[0.0197, 0.0497]$ | $(0.1667, 0.1590)$ | $[0.4020, 0.6140]$ | $(0.1387, 0.1606)$ |
| 278.00 | $\mathrm{sI} + \mathrm{sII} + F$ | $[0.0241, 0.0588]$ | $(0.1677, 0.1612)$ | $[0.3441, 0.5346]$ | $(0.1589, 0.1679)$ |
| 284.00 | $L_w + \mathrm{sI} + \mathrm{sII}$ | — | — | $[0.3695, 0.5660]$ | $(0.1489, 0.1643)$ |
| 284.00 | $\mathrm{sI} + \mathrm{sII} + F$ | — | — | $[0.3525, 0.5414]$ | $(0.1550, 0.1665)$ |

---

## 5. 2 成分 $\mathrm{CH_4} + \mathrm{C_3H_8}$ 系：単調な sI/sII 転移と流体凝縮

2 成分 $\mathrm{CH_4} + \mathrm{C_3H_8}$ 系は 2 点で $\mathrm{CH_4} + \mathrm{C_2H_6}$ 系と異なる。第 1 に、プロパンは大きすぎて $\mathrm{sI}$ のいずれのケージにも入れないため、純 $\mathrm{C_3H_8}$ は大きい $5^{12}6^4$ ケージを通じて $\mathrm{sII}$ のみを安定化する。第 2 に、$50.0\,\mathrm{atm}$ ではプロパンが臨界温度を大きく下回る（$T_c = 369.83\,\mathrm{K}$）ため、炭化水素の強い気液凝縮（$V + L_{\mathrm{HC}}$）が生じる。図 5 に $250$–$295\,\mathrm{K}$ の計算結果（Model A、PR-EOS）を示す。

> **図 5 キャプション（[fig5_ch4_c3h8_matterhorn.png](figures/fig5_ch4_c3h8_matterhorn.png)）**: 炭化水素の気液凝縮を伴う $P = 50.0\,\mathrm{atm}$（Model A、PR-EOS）における 2 成分 $\mathrm{CH_4} + \mathrm{C_3H_8}$ 混合水和物の相挙動。(a) 単一の $\mathrm{sI} \to \mathrm{sII}$ 転移 $Q_1$（$y_2 = 3.31 \times 10^{-4}$、挿入図）と水平な四相 VLE プラトー（$L_w + \mathrm{sII} + V + L_{\mathrm{HC}}$、$y_2 \in [0.276, 0.727],\; T_{\max} = 294.33\,\mathrm{K}$）を示す三相分解曲線 $T_{\mathrm{diss}}(y_2)$。(b) $T = 275.0\,\mathrm{K}$ の $(f_1, f_2)$ 安定マップ：炭化水素の VLE タイラインが $\mathcal{C}_F$ 上の $(3.70, 0.372)\,\mathrm{MPa}$ の鋭い内向き角（赤菱形）に縮退している。(c) $275.0\,\mathrm{K}$ の組成断面 $(r_1, r_2)$：細い $\mathrm{sI}$ 領域、単一の $\mathrm{sI} + \mathrm{sII}$ ギャップ、$r_2 \le 8/136$ で抑えられる $\mathrm{sII}$ 領域、および鋭い $H_{\mathrm{sII}} + V + L_{\mathrm{HC}}$ 頂点を示す。(d) $250$–$295\,\mathrm{K}$ の $(z_2, r, T)$ 3D 安定体積：四相 VLE プラトー全体が単一の鋭い四相頂点（$z_2 = 0.3894,\; r = 0.1487,\; T = 294.33\,\mathrm{K}$）に写像され、流体リッチ面に沿って鋭い $H_{\mathrm{sII}} + V + L_{\mathrm{HC}}$ の折り目が下っている。

$\mathrm{CH_4} + \mathrm{C_2H_6}$ 系との定性的な違いが 2 つ明瞭に現れる。第 1 に、$\mathrm{sI}$ は $\mathrm{C_3H_8}$ を収容できないため、高プロパン分率で $\mathrm{sI}$ へ戻ることはない。構造転移 $Q_1$（$\mathrm{sI} \to \mathrm{sII}$）は $y_2 = 3.31 \times 10^{-4},\; T = 279.58\,\mathrm{K}$［図 5(a) 挿入図］で一度だけ起こり、ほぼ純 $\mathrm{CH_4}$ の $\mathrm{sI}$（$z_2 = 0.00020,\; r = 0.16728$）から $\mathrm{sII}$（$z_2 = 0.03580,\; r = 0.16036$）へジャンプする。これより高いプロパン分率ではすべて純 $\mathrm{C_3H_8}$（$T_{\mathrm{diss}} = 279.36\,\mathrm{K},\; r_2 = 0.05880,\; n_H = 17.008$；$8/136$ 大ケージがほぼ満杯で $16/136$ 小ケージがすべて空）まで $\mathrm{sII}$ のみが安定である。

第 2 に、炭化水素の気液凝縮は流体組成空間と水和物組成空間の間に際立った幾何学的対比を生む。$(y_2, T)$ 図［図 5(a)］では、$V + L_{\mathrm{HC}}$ への相分離が $T_{\max} = 294.33\,\mathrm{K}$ において全体流体組成の $45\,\mathrm{mol\%}$（$y_2 \in [0.276, 0.727]$）にわたる平坦な水平の四相プラトー（$L_w + \mathrm{sII} + V + L_{\mathrm{HC}}$）を作る。この全区間にわたって全体のプロパン分率 $y_2$ を変えても、気相と液相の相対量が変わるだけでゲストフガシティー $(f_1^{\mathrm{VLE}}, f_2^{\mathrm{VLE}})$ は変化しない。水和物組成 $\mathbf{r}^{\mathrm{sII}}(\mathbf{f})$ は $(f_1, f_2)$ の一価関数であるため、$V + L_{\mathrm{HC}}$ と共存する水和物はプラトー上のどの点でも完全に同一の組成 $z_2 = 0.3894,\; r = 0.1487$（$r_1 = 0.0908,\; r_2 = 0.0579,\; n_H = 6.724$）をとる。したがって 3D $(z_2, r, T)$ 図［図 5(d)］では、気相枝分解曲線（$L_w + \mathrm{sII} + V$、左）と液相枝曲線（$L_w + \mathrm{sII} + L_{\mathrm{HC}}$、右）が単一の鋭い四相頂点（赤菱形）で出会う。$294.33\,\mathrm{K}$ より低温側では、$\mathcal{C}_F(T, P)$ 上の VLE 角［図 5(b)、$T = 275.0\,\mathrm{K}$ で $(3.70, 0.372)\,\mathrm{MPa}$］が各等温 $\mathrm{sII}$ 断面の流体リッチ境界上の鋭い頂点へ写像される［図 5(c)］。温度が下がるにつれ、この頂点は $\mathrm{sII}$ 安定体積の流体リッチ面を氷領域まで下る鋭い三相折り目（$H_{\mathrm{sII}} + V + L_{\mathrm{HC}}$、図 5(d) の赤線）を描く。

---

## 6. モデル独立性および圧力感度の検証（Model-Independence and Pressure Sensitivity Tests）

Model A は 1-shell 空洞半径と調整済み $\mathrm{C_2H_6}$ パラメータ（`ETHANE_SII`）を用いているため、第 4・5 節の 3D 相図トポロジーがパラメータ調整に依存していないかを検証することが重要である。そこで Model B（GenIce の 3-shell 酸素殻、無修正の Sloan–Koh Kihara パラメータ [sloan2008]、TIP4P/Ice 空格子差 [matsumoto2022]）および Model C（$a = 0$ の純 12–6 LJ＋MT2022 半径 [matsumoto2022]）で計算を繰り返し、さらに Model A を $30$–$100\,\mathrm{atm}$ の圧力範囲および理想気体近似で検証した。

#### 表 5: $P = 50.0\,\mathrm{atm}$（PR-EOS）におけるモデル独立性検証
（$273.15\,\mathrm{K}$ での純ガス解離圧の実験値は $\mathrm{CH_4} \approx 2.56\,\mathrm{MPa},\; \mathrm{C_2H_6} \approx 0.488\,\mathrm{MPa},\; \mathrm{C_3H_8} \approx 0.176\,\mathrm{MPa}$ [sloan2008]）

| モデル | $P_{\mathrm{diss}}(273.15\,\mathrm{K})$ $\mathrm{CH_4}$ ($\mathrm{sI}/\mathrm{sII}$) [MPa] | Guest 2 [MPa] | $Q_1$ ($y_2, T$) | $Q_2$ ($y_2, T$) | $T_{\max}$ [K] | 3D トポロジー |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **$\mathrm{CH_4} + \mathrm{C_2H_6}$** | | | | | | |
| Model A (1-shell Kihara) | 2.664 / 2.705 | 0.488 ($\mathrm{sI}$) | 0.00436, 279.81 K | 0.27975, 287.00 K | 290.10 | 3 体積・2 ギャップ |
| Model B (3-shell, 無調整) | 2.635 / 2.655 | 0.511 ($\mathrm{sI}$) | 0.00054, 279.84 K | 0.34050, 289.02 K | 291.38 | 3 体積・2 ギャップ |
| Model C (Pure LJ, $a=0$) | 2.559 / 2.831 | 0.488 ($\mathrm{sI}$) | 0.01587, 281.11 K | 0.15711, 286.02 K | 291.48 | 3 体積・2 ギャップ |
| **$\mathrm{CH_4} + \mathrm{C_3H_8}$** | | | | | | |
| Model A (1-shell Kihara) | 2.664 / 2.705 | 0.141 ($\mathrm{sII}$) | 0.000331, 279.58 K | — | 294.33 | 2 体積・VLE 頂点 |
| Model B (3-shell, 無調整) | 2.635 / 2.655 | 0.269 ($\mathrm{sII}$) | 0.000030, 279.80 K | — | 298.31 | 2 体積・VLE 頂点 |

> **図 6 キャプション（[fig6_model_sensitivity.png](figures/fig6_model_sensitivity.png)）**: $50.0\,\mathrm{atm}$（PR-EOS）における $\mathrm{CH_4} + \mathrm{C_2H_6}$ 3D $\mathrm{sI}/\mathrm{sII}$ 相図のモデル独立性検証。左：Model A（1-shell Kihara）、中央：Model B（パラメータ調整なしの 3-shell Kihara）、右：Model C（$a = 0$ 純 12–6 LJ）。上段：$T_{\mathrm{diss}}(y_2)$；中段：$T = 278.0\,\mathrm{K}$ の $(r_1, r_2)$ 断面；下段：図 3(a) と同一視点から見た、$260\,\mathrm{K}$ から $T_{\mathrm{ice}}(P)$（暗シアン輪郭）をまたぎ $T_{\max}$ に至る 3D 単相安定体積（$\mathrm{sI}$ 青、$\mathrm{sII}$ 橙）および $\mathrm{sI} + \mathrm{sII}$ 共存体積（半透明グレー）。どのモデルも同一の 3 体積・2 ギャップトポロジーを再現する。

表 5 と図 6 は、3 つのモデルすべてが $\mathrm{CH_4} + \mathrm{C_2H_6}$ に対して完全に同じ定性的 3D トポロジー（再帰的 $\mathrm{sI} \to \mathrm{sII} \to \mathrm{sI}$、2 本の四相タイライン $Q_1, Q_2$、$I_h$・$L_w$ 両温度域にわたる 3 つの独立した単相領域と 2 つの $\mathrm{sI} + \mathrm{sII}$ 共存ギャップ、および高エタン $\mathrm{sI}$ の極大）を与えることを示している。定量的には、$Q_1$ の位置は純 $\mathrm{CH_4}$ における $\mathrm{sI}$ と $\mathrm{sII}$ の小さな自由エネルギー差に敏感である（Model A, B では $P_{\mathrm{diss}}$ 差が $0.02$–$0.04\,\mathrm{MPa}$ であるのに対し Model C では $0.27\,\mathrm{MPa}$ となり、$Q_1$ が $y_2 = 0.00054$ から $0.01587$ へ移動する）が、大域的な 3D トポロジーは変わらない。Model B は $\mathrm{CH_4} + \mathrm{C_3H_8}$ に対しても同一の 2 体積・1 ギャップ・鋭い VLE 頂点トポロジー（$Q_1: y_2 = 3.0 \times 10^{-5},\; T_{\max} = 298.31\,\mathrm{K}$）を再現する。

> **図 7 キャプション（[fig7_pressure_eos_sensitivity.png](figures/fig7_pressure_eos_sensitivity.png)）**: $30\,\mathrm{atm}$（亜臨界 $\mathrm{C_2H_6}$）、$50\,\mathrm{atm}$（臨界近傍 $V + L_{\mathrm{HC}}$ ドーム）、$100\,\mathrm{atm}$（VLE ドームなしの超臨界流体）、および $50\,\mathrm{atm}$ 理想気体における $\mathrm{CH_4} + \mathrm{C_2H_6}$ $\mathrm{sI}/\mathrm{sII}$ 共存（Model A）の圧力・EOS 検証。上段：$T_{\mathrm{diss}}(y_2)$；下段：等温 $(r_1, r_2)$ 断面。すべての条件で 3 領域トポロジーが維持される。

図 7 は、圧力を亜臨界（$30\,\mathrm{atm}$）・臨界近傍（$50\,\mathrm{atm}$）・超臨界（$100\,\mathrm{atm}$、炭化水素の $V + L_{\mathrm{HC}}$ ドームが消滅）へ変化させても、あるいは $50\,\mathrm{atm}$ で PR-EOS を理想気体混合に置き換えても、$\mathrm{CH_4} + \mathrm{C_2H_6}$ の 3 体積トポロジーが変わらないことを確認している。圧力を $30$ から $100\,\mathrm{atm}$ へ上げると $Q_2$ は $y_2 = 0.274$ から $0.337$ へ滑らかに移動する。したがって 3 体積・2 ギャップ構造は多ケージ vdWP 熱力学の頑健な帰結であり、$\mathrm{CH_4} + \mathrm{C_3H_8}$ の鋭い頂点と側面の折り目は炭化水素の気液凝縮から直接生じる。

さらに、より繊細な 2 つの効果――$W + \mathrm{sI} + \mathrm{sII}$ 境界と $\mathrm{sI} + \mathrm{sII} + F$ 境界の分離、および剛体格子仮定（$f_i^\alpha$ が $P$ 非依存）――の感度を検証した。高エタン側（$Q_2$）では 3 モデルすべて、かつ $50$・$100\,\mathrm{atm}$ の双方で $r^{\mathrm{sI}} > r^{\mathrm{sII}}$ が成り立ち、流体リッチ側の $\mathrm{sI}$ 境界は一貫して低 $z_2$ 側へシフトする（Model A で $\Delta z_2 = 0.11$–$0.14$、Model B で $0.03$–$0.05$、Model C で $0.03$–$0.04$）。しかし低エタン側（$Q_1$）では、$\mathrm{sII}$ の化学量論上限（$24/136 = 0.1765$）が $\mathrm{sI}$（$8/46 = 0.1739$）をわずかに上回るため、メタン満充填近傍での $r^{\mathrm{sI}} - r^{\mathrm{sII}}$ の符号がケージモデルに依存する。Model A では $r^{\mathrm{sI}} > r^{\mathrm{sII}}$ により $270\,\mathrm{K}$ で狭い $\mathrm{sII} \to \mathrm{sI}$ 窓（$\Delta z_2 = 0.0016$）が開くのに対し、Model B の $250\,\mathrm{K}, 50\,\mathrm{atm}$ では符号が逆転して $r^{\mathrm{sII}} > r^{\mathrm{sI}}$（$\mathcal{C}_F$ 上で $0.1744$ 対 $0.1725$）となる。式 (16) と完全に一致して、この符号反転により流体リッチ側ギャップ（$z_2 \in [0.0002, 0.0010]$）が氷リッチ側ギャップ（$z_2 \in [0.0035, 0.0140]$）より低 $z_2$ 側へずれ、非重複窓（$0.0010 < z_2 < 0.0035$）において $r$ を増やすと逆向きの完全転移 $\mathrm{sI} \to \mathrm{sI} + \mathrm{sII} \to \mathrm{sII}$ が駆動される。

格子の圧縮性について、クラスレート水和物の体積弾性率は $K \approx 9\,\mathrm{GPa}$（$\kappa_T \approx 0.11\,\mathrm{GPa}^{-1}$）である。$50\,\mathrm{atm}$（$5.07\,\mathrm{MPa}$）での静水圧圧縮による空洞半径の収縮はわずか $\Delta R/R \approx -\kappa_T P / 3 \approx -1.9 \times 10^{-4}$（$\Delta R \approx -0.0008\,\text{Å}$）であり、2 次弾性エネルギー項 $\frac{1}{2}\kappa_T V P^2 \approx 3.2 \times 10^{-5}\,\mathrm{kJ/mol}$ は線形項 $\Delta V_w^{\beta-L} P = 0.0233\,\mathrm{kJ/mol}$ に比べて無視できる。Model A に一様な $\Delta R/R = -1.9 \times 10^{-4}$ 圧縮を適用しても、$\mathrm{CH_4}$ の $T_{\mathrm{diss}}$ 変化は $+0.017\,\mathrm{K}$、$Q_2$ は $y_2 = 0.2798 \to 0.2821$ に留まり 3D トポロジーは不変であるが、低エタン側の狭い $270\,\mathrm{K}$ 窓（$\Delta z_2 = 0.0016$）は $Q_1$ の $y_2 = 0.00436 \to 0.00487$ シフトによって閉じる。はるかに高圧な $500$–$1000\,\mathrm{atm}$（$|\Delta R/R| \sim 2$–$4 \times 10^{-3}$）では、圧縮が窮屈な $5^{12}6^2$ ケージを広い $5^{12}6^4$ ケージより不安定化させるため $Q_2$ が顕著に移動する（$-0.38\%$ で $y_2 = 0.336$）。定圧格子緩和 [tanaka2018a, tanaka2018b] を組み込む場合、$\omega^\alpha(T, P, \mathbf{f})$ は水 1 分子あたりの体積 $v = V/N_w$ に関する最小化 $\min_v \hat{\omega}^\alpha(T, P, \mathbf{f}; v)$ に置き換わる。包絡線定理により、格子が力学的に安定（$\partial^2\hat{\omega}^\alpha/\partial v^2 > 0$）である限り $\partial\omega^\alpha/\partial\mu_k = -r_k^\alpha$ と $\omega^\alpha$ の凹性は厳密に保たれる。数値計算上は、各 $\Phi^\alpha(\mathbf{f})$ の評価の内側に $v$ に関する 1 次元スカラー最小化を 1 層加えるだけでよく、外側のフガシティー空間不等式の構造自体はそのまま維持される。

---

## 7. 結論と展望（Conclusions and Outlook）

本研究では、$T_{\mathrm{ice}}(P)$ をまたぐ単成分共存境界と混合ガスの 3D 多構造（$\mathrm{sI}/\mathrm{sII}$）相図を統一する、有効ゲストフガシティー空間 $(f_1, f_2)$ での非化学量論的クラスレート水和物相図のグランドポテンシャル定式化を開発した。vdWP グランドポテンシャルは水の化学ポテンシャル $\mu_w^\alpha(T, P, \mathbf{f})$ そのものであり、各構造が厳密に下に凸な自由エネルギー曲面をもつため、共通接平面による平衡条件は $(f_1, f_2)$ 空間上の単純なスカラー不等式に帰着する。自動氷–液相水切替および流体相の下凸包 VLE 処理を組み合わせることで、反復フラッシュ計算の収束破綻なしに厳密な単相安定体積と多相タイラインが得られる。

この枠組みを 2 つの代表的な 2 成分ガス混合系へ適用することにより、従来の $(P, T, y)$ 分解図では見えない 3 つの一般的な物理的特徴が明らかになった。

1. $\mathrm{CH_4} + \mathrm{C_2H_6}$ 系では、再帰的 $\mathrm{sI} \to \mathrm{sII} \to \mathrm{sI}$ 転移が広い $\mathrm{sI} + \mathrm{sII}$ 共存ギャップで隔てられた 3 つの独立した単相体積を作り、密閉容器内の $\mathrm{sI} + \mathrm{sII}$ 共存が幅ゼロの境界ではなく広い平衡領域であることを示す。
2. ギブズ–デュエム関係式 (16) により、水リッチ条件から流体リッチ条件へ移ると、水 1 分子あたりのゲスト充填比が大きい構造が有利になる。$\mathrm{CH_4} + \mathrm{C_2H_6}$ 系の高エタン側ではすべてのモデルと圧力で $r^{\mathrm{sI}} > r^{\mathrm{sII}}$ が成り立ち、高充填側で $\mathrm{sI} + \mathrm{sII}$ ギャップが低 $z_2$ 側へ大きくシフトする。$T_{\mathrm{ice}}(P)$ 以下の低エタン側では、このシフトによって非重複窓が開き、$(T, P, z_2)$ 固定のまま全体のゲスト/水比のみを増やすことで単相 $\mathrm{sI}$ と単相 $\mathrm{sII}$ の間の完全な平衡構造転移が起こる。転移の向き（$270\,\mathrm{K}$ の Model A では $\mathrm{sII} \to \mathrm{sI}$、$250\,\mathrm{K}$ の Model B では $\mathrm{sI} \to \mathrm{sII}$）は $r^{\mathrm{sI}} - r^{\mathrm{sII}}$ の符号によって決まる。
3. $\mathrm{CH_4} + \mathrm{C_3H_8}$ 系では、炭化水素の気液凝縮が広い流体組成範囲にわたって $(f_1, f_2)$ を一定に固定するため、$(y_2, T)$ 図の広い水平の四相プラトーが 3D 水和物組成空間の単一の鋭い四相頂点へ集約され、流体リッチ面に沿って鋭い $H_{\mathrm{sII}} + V + L_{\mathrm{HC}}$ の折り目が現れる。

3-shell Kihara、純 Lennard-Jones、および $30$–$100\,\mathrm{atm}$ の圧力掃引による検証により、これらの定性的な 3D 特徴はすべてポテンシャルモデルや圧力領域に依存しないことが確認された。

同じ定式化は、構造 H 型（`HS3`）のようなより高次の多形、水相への有限溶解度を含む $\mathrm{CH_4} + \mathrm{CO_2}$ 混合系、さらには定圧格子緩和を伴う全原子 3D ケージ自由エネルギー積分 [tanaka2018a, yagasaki2026] へ自然に拡張できる。今後はこれらの拡張を用いて、非化学量論的共存幾何と一般的な構造選択性原理 [matsumoto2022] とを結びつける予定である。

---

## データおよびコードの公開（Data and Code Availability）

すべての熱力学ソルバーはオープンソース Python ライブラリ `vdwp`（https://github.com/vitroid/vdwp）に実装されており、本稿の解析スクリプトおよび図作成ルーチンはすべて関連リポジトリ `M2026`（https://github.com/vitroid/M2026）にて公開している。

## 謝辞および生成 AI 使用の開示（Acknowledgments and Declaration of Generative AI Use）

本研究は、JSPS 科研費（Grant No. 24K22187）、JSPS 地域中核・特色ある研究大学強化促進事業（J-PEAKS、Grant No. JPJS00420230010）、および自然科学研究機構 計算科学研究センターによる計算資源の提供（課題番号 26-IMS-C031）の支援を受けて行われた。クラスレート水和物の熱力学および相図に関する有益な議論に対し、田中秀樹氏ならびに矢ヶ崎琢磨氏に感謝する。本研究の遂行にあたり、著者はソフトウェアのリファクタリング、数値プロットスクリプトの作成、文献照合、および草稿執筆において AI コーディング・執筆アシスタント（Google Gemini）と協働した。物理的定式化の着想と全解析の指揮は著者が行い、すべての数式・数値結果・図・引用文献を著者が独立に検証したうえで、本稿の科学的内容に対して全責任を負う。
