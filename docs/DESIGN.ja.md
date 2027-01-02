# Operadica 設計文書

最終更新: 2027-01-02(v1.0.15)

## 1. 目的

operad の標準的な理論を、Mathematica 上で実際に計算しながら理解し、使えるようにする。
最初の非自明な到達点を May の recognition theorem に置く。

「証明する」のではなく、**定理の主張と証明の部品をすべて実行可能にする**ことを目標にする。
一般の弱同値の主張そのものは Mathematica の外(人間の証明、必要なら Lean)に残る。

第二の方向として、operad に基づいて、格子 cochain の上でゲージ理論を構成的に作る指針を探る。

- 格子作用を、cochain の演算(δ、∪、∪ᵢ)と、E∞ operad が与えるその間のホモトピーの組み合わせとして書く。
- 可換なゲージ場は Villain 形式(実数の接続と整数の flux の組)で扱い、作用を Deligne–Beilinson 積から組み立てる。
- ゲージ変分と離散的な不変性(Pontryagin 平方、Chern–Simons 型)を記号的に検査し、補正項がどこから来るかを operad の側から説明する。
- 作用を K(A, n) の cocycle として読み、圏の側の量(associator、braiding、spin)と照合する。

これは Wilson 流の格子ゲージ理論の代わりではない。非可換ゲージ場の力学は cochain に乗らない。
届くのは、可換な場、高次形式対称性の背景場、アノマリー、θ 項などの位相的な部分である。

現状は途中経過で、既知の構成の再現までである。どこまで構成的に作れるかを探っている。

## 2. 設計思想

### 2.1 cochain を第一級の対象にする

格子 cochain と、Steenrod の高次 cup 積(立方格子では Chen–Tata の公式)を、
応用として後から載せるのではなく、最初の「代数」の例として入れる。
発展的な格子ゲージ理論の定式化(高次形式対称性、アノマリー、Pontryagin 平方)で
実際に使う演算が、そのまま operad の具体例になるようにする。

### 2.2 四つの層と利用上の分離

層ごとに文脈(context)を分け、単独でロードできるようにする。依存は一方向。

| 層 | 文脈 | 依存 | 内容 |
|---|---|---|---|
| operad | ``Operadica`Trees` `` | なし | 木、接ぎ木、列挙 |
| operad | ``Operadica`Operads` `` | Trees | operad オブジェクト、公理と同変性の検証器、代数 |
| operad | ``Operadica`Rewriting` `` | Trees | 書き換えによる商、正規形、合流性 |
| operad | ``Operadica`LittleCubes` `` | なし | little n-cubes operad(Eₙ)、配置の空間の脈体と Betti 数 |
| operad | ``Operadica`Loops` `` | LittleCubes | little cubes の n 重ループ空間への作用、近似写像 CₙX → ΩⁿΣⁿX、配置の道の braid |
| operad | ``Operadica`Graded` `` | Trees | 線形結合、Koszul 符号つきの次数付き operad、微分、鎖複体の整係数ホモロジー |
| operad | ``Operadica`AInfinity` `` | Trees, Graded, Rewriting | A∞ operad、associahedron |
| operad | ``Operadica`Presented` `` | Graded | 生成元と関係式による対称 operad:Com、Lie、Ass、Poisson、Gerstenhaber、Pₙ |
| operad | ``Operadica`BarrattEccles` `` | Graded | Barratt–Eccles operad(E∞)、Eₙ の段、区間と立方体への作用、無順序の配置と braid 群のホモロジー |
| operad | ``Operadica`BarConstruction` `` | Graded | delooping:アーベル群の反復 bar 構成、Eilenberg–MacLane 空間 K(A, n) |
| カテゴリ | ``Operadica`EnCategories` `` | なし | 点付き Eₙ モノイダル圏:五角形、六角形、spin |
| 格子ゲージ理論 | ``Operadica`Lattice` `` | なし | cochain、δ、∪、∪ᵢ、局所的な多重線形演算、周期的な格子の上の配列での評価 |
| 格子ゲージ理論 | ``Operadica`Gauge` `` | Lattice | 多重線形展開、ゲージ変分、作用 |
| 格子ゲージ理論 | ``Operadica`Simplicial` `` | Lattice | 同じ cochain の式を単体の上で評価する:Steenrod の ∪ᵢ |
| 格子ゲージ理論 | ``Operadica`Villain` `` | Lattice | modified Villain 形式の U(1) ゲージ場、differential cochain、Deligne–Beilinson 積、BF・Chern–Simons の作用、θ 項、奇数 level の障害とそれを消す符号(Grassmann 積分)、framing のある Wilson loop、Čech–de Rham の形と星積(arXiv:2601.15939 との照合)、コンパクトな link 変数からの Villain 場とその観測量(位相電荷、Chern–Simons の位相、Wilson loop、Polyakov loop)、Villain の重みと Z_N の模型の双対性、自由場としての modified Villain の厳密な期待値 |
| 格子ゲージ理論 | ``Operadica`ChernSimonsMaxwell` `` | Lattice | Xu–Chen の格子 Chern–Simons–Maxwell 理論を Gauss 積分として:T³ の分配関数と縮退、伝播関数、bulk の減衰とエッジのモード、Wilson loop と framing の重み、層ごとに変わる cup 積(層 1 つ、何層か、ゆっくりの極限、規約の一周) |
| 格子ゲージ理論 | ``Operadica`NonAbelian` `` | Lattice | SO(3)、PSU(N)、O(r) の格子ゲージ場:SU(2)、SU(N)、Pin⁺(r) への持ち上げと、中心に値を取る cochain('t Hooft の flux、離散的な Stiefel–Whitney 類)、Z_N monopole と、それが現れない十分条件。SU(2) の格子ゲージ場の、面と立方体の中への内挿と、Chern–Simons 位相の鞍点の数値積分(Zhang–Chen) |
| 橋 | ``Operadica`EInfinity` `` | Graded, BarrattEccles, Lattice | 格子 cochain への E∞ operad の作用:∪ᵢ とその間のホモトピー |
| 橋 | ``Operadica`Bridge` `` | Trees, Operads, LittleCubes, Loops, Graded, Presented, BarrattEccles, BarConstruction, Lattice, Simplicial, Villain, EnCategories | 層をつなぐ主張 |

- 格子ゲージ理論の計算をしたい人は ``Operadica`Gauge` `` だけをロードすればよく、operad を知る必要はない。
- カテゴリ層と格子層は operad 層に依存しない。三者が同じものであることは橋で初めて述べる。
- ``Needs["Operadica`"]`` は全部をロードする。
- v0.91.0 から、格子 Chern–Simons–Maxwell 理論の関数(`ChernSimonsMaxwell…` の 15 個と `DisplacedLinkingNumber`)は、層 ``Operadica`ChernSimonsMaxwell` `` にある(それまでは Villain の層に置いていた。定義とテストの中身は変えていない。テストは `Tests/ChernSimonsMaxwell.wlt` で、TestID は `Villain-…` の名前のまま。
  新しい層が使う Villain の層の内部の補助関数 3 つ(`vpExp`、`vfArrays`、`vfDegree`。1〜2 行ずつ)は、写しを新しいファイルに置いた。依存は Lattice だけ。関数の説明は、これまでどおり 3.9 節にある)。

### 2.3 物理学者にとって読めること

- 値は格子の添字記法で出る。`f[x, {mu, nu}]` は点 `x`、`(mu, nu)` 面のプラケット上の値。
- cochain の式(`Cup[a, Coboundary[b]]` など)は cell 上で評価するまで記号のまま残る。
  論文の式と見比べられ、`a -> a + Coboundary[lam]` のような置換がそのまま効く。
- 位相は 1 を法とする有理数で持つ(`x` は `exp(2πi x)`)。五角形・六角形の検査は厳密。
- 符号規約は文献の式に合わせ、どの式に合わせたかをコードとテストに書く。

## 3. 表現

### 3.1 木と operad

木は `OpLeaf` か、不活性な頭部 `h` を持つ式 `h[t1, ..., tk]`。
Mathematica の式がそのまま平面根付き木であり、部分合成 ∘ᵢ は i 番目の葉への挿入である。

operad は次のキーを持つ Association。すべての operad がこの一つのインターフェースを持ち、
同じ検証器(`OperadAxiomCheck`、`OperadEquivarianceCheck`)を通る。

| キー | 意味 |
|---|---|
| `"Elements"` | arity n ↦ その arity の元のリスト |
| `"Compose"` | `{x, i, y}` ↦ x ∘ᵢ y |
| `"Unit"` | 恒等演算 |
| `"Equal"` | 等しさの判定(省略時は `SameQ`) |
| `"Action"` | `{x, s}` ↦ x·s。対称群の右作用(対称 operad のとき) |

対称群の規約(`reference/operad_reference.py` で確認):
置換 s はリスト `{s(1), ..., s(n)}`。作用は右作用で `(x·s)·t = x·(st)`、`(st)(j) = s(t(j))`。
関数に対しては `(f·s)(x₁..xₙ) = f(x_{s⁻¹(1)}, ..)`。
同変性は `(a·s) ∘ᵢ (b·t) = (a ∘_{s(i)} b)·(s ∘ᵢ t)`、`s ∘ᵢ t = PermutationCompose[s, i, t]`。

### 3.2 little cubes

配置は立方体のリスト、立方体は区間 `{a, b}` のリスト。合成はアフィン写像による挿入、
対称群はラベルの付け替え `(c·s)_j = c_{s(j)}`。
公理は端点の多項式恒等式なので、端点を記号にした一般の配置で検証する(全配置に対する証明)。

**ループ空間への作用**(``Operadica`Loops` ``、`reference/loops_reference.py` で確認)。
recognition theorem の出発点は「n 重ループ空間は little n-cubes の代数である」ことで、これを実行できる形にする。
ΩⁿY の点は、単位 n-立方体から Y への写像で境界を基点に送るもの(ここでは点 t に適用できて、境界で `LoopBase` を返すもの)。
k 個の立方体の配置 c は

`θ(c; g₁, …, g_k)(t) = gᵢ(cᵢ⁻¹(t))`(t が i 番目の立方体の内部にあるとき。それ以外は基点)

で作用する(`LoopAction[c][g1, …, gk]`)。`GenericLoop[name]` は内部の点 t で `name[t]` を返す一般のループ。

- 代数の公理(単位、合成 `θ(c∘ᵢd; …) = θ(c; …, θ(d; …), …)`、同変性)は点ごとの等式である。両辺は端点の作る格子の上で
  区分的にアフィンなので、格子の各 cell の n+1 個の点で比べれば、その配置については格子の外のすべての点での証明になる
  (`LoopSamplePoints`、`LoopEqualQ`)。配置は有理数の端点を持つ具体的なものを使う(検証の強さは「与えた配置について」)。
- n = 1 では `{[0, 1/2], [1/2, 1]}` がループの合成。3 つのループの 2 通りの合成は、3 つの区間の異なる配置
  (したがって異なる写像)で、配置を直線でつなぐ道が operad の中にある:結合則はホモトピーを除いて成り立つ。
- n ≥ 2 では、2 つの立方体が互いのまわりを回る道 `SwapPath[n][s]` があり、s = 1 で 2 つが入れ替わる:
  積はホモトピーを除いて可換(Eckmann–Hilton)。s = 2 まで行くと元に戻り、これが二重 braiding にあたる
  (n = 2 では C₂(2) ≃ S¹ の生成元、n ≥ 3 では可縮)。
- **配置の道の braid**(`reference/braiding_reference.py` で確認):n ≥ 2 の配置の道を最初の 2 方向で読む。
  立方体を中心の (x, y) の辞書式順序で左から並べる(`ConfigurationOrder`)。隣り合う 2 つが 2 つの標本点の間で
  入れ替わったとき、相対位置 r(右の中心 − 左の中心)が反時計回りに回っていれば生成元 σᵢ(左から来た立方体が下を通る)、
  時計回りなら σᵢ⁻¹ とする(前後の r の外積 `r₀ × r₁` の符号)。`PathBraid[path, {s0, s1}, steps]` は braid を
  整数のリストで返す(i が σᵢ、−i がその逆)。`ExchangeCount` は指数和で、立方体 2 個なら反時計回りの半回転の数。
  - 標本の間で相対位置が半回転したり、隣り合わない立方体が入れ替わったり、2 つの中心が平面で重なったりすると
    `$Failed` を返す(steps を増やす)。`SwapPath[2]` の半分は `{1}`、全部は `{1, 1}`、逆向きは `{−1}`。1 歩では読めない。
  - operad の合成で作った道、つまり `SwapPath[2]` の 2 つの正方形に正方形の列を入れた道は、block の braid になる。
    1 個と 2 個で `{1, 2}`、2 個と 1 個で `{2, 1}`、2 個と 2 個で `{2, 1, 3, 2}`。
  - 参照実装では、乱歩で作った道について、指数和が独立に数えた半回転の数(3 個のときは巻き数の和の 2 倍)に一致すること、
    標本を細かくしても braid が変わらないこと(Burau 表現で比較)を確かめている。
- **3 次元では braid は不変量でない**:`SwapHomotopy[u][s]` は、little 3-cubes 2 個の配置の空間の中で、
  反時計回りの半回転(u = 0)を時計回りの半回転(u = 1)に、端点を動かさずにつなぐ。半回転の面を第 1 方向の
  まわりに回すだけである。途中(u = 1/2)では 2 つの中心が平面への射影で重なり、braid は読めない。
- **近似写像**:単位 `η(x)(t) = [t, x]`(`SuspensionUnit`)から `α(c; x₁, …, x_k) = θ(c; η(x₁), …, η(x_k))` が
  May の写像 CₙX → ΩⁿΣⁿX である(`ApproximationMap`)。α は代数の射で、合成した配置の像は、像への作用に等しい。
  ホモロジーでの帰結(自由 Pₙ-代数との一致)は 6 節の近似定理の小節。

### 3.3 次数付き operad と A∞

線形結合は `LBasis[x]` のスカラー倍の和で表す。自由な次数付き operad では、木の単項式を
頂点のラベルの**前順**(式として書いたときに頭部が現れる順)でのテンソル積とみなす。
部分合成は Koszul 符号を持つ:

- `s ∘ᵢ t = (−1)^(|t|·D) (接ぎ木)`。D は s の頂点のうち葉 i より後にあるものの次数の和。
- 公理は、逐次 `(a∘ᵢb)∘_(i+j−1)c = a∘ᵢ(b∘ⱼc)`、並列 `(a∘ᵢb)∘_(k+m−1)c = (−1)^(|b||c|)(a∘ₖc)∘ᵢb`。
- 次数 −1 の導分 d は生成元での値で決まる。

A∞ operad は生成元 `OpM[n]`(arity n、次数 n−2)と

`d mₙ = Σ_{p+q=n+1} Σ_{i=1}^{p} (−1)^(i+q(p−i)) m_p ∘ᵢ m_q`

で与える(Loday–Vallette の符号)。`d² = 0` が Stasheff の関係式である。
arity n の部分は associahedron Kₙ の胞体鎖複体で、ホモロジーは次数 0 に 1 次元だけ残る
(A∞ は As の分解)。`DGOperadCheck`、`StasheffRelationsQ`、`AssociahedronBetti`。

有限な鎖複体のホモロジーは、有理数係数の Betti 数(`ChainBetti`)と、整数係数の群(`ChainHomology`)の
両方を計算できる。後者は微分の行列の Smith 標準形(`SmithInvariants`)から求め、群を巡回群の直和として返す
(0 は Z、t は Z_t。`{0, 2}` は Z + Z₂、`{}` は 0)。ねじれ(torsion)が見えるのは整数係数だけである。
`IntegerKernel` は整数行列の核の、整数の上での基底を返す(cycle の基底。`NullSpace` は有理数の上の基底しか返さない)。
`ModularBetti[groups, p]` は、整数係数のホモロジー群から Z_p 係数の Betti 数を普遍係数定理で求める
(Z は 1 回、p で割れる位数の巡回群はその次数と次の次数で 1 回ずつ数える)。

### 3.4 生成元と関係式による対称 operad

二項の生成元と二次の関係式で与えた対称 operad を、線形代数で計算する(``Operadica`Presented` ``)。

- ラベル付きの木:葉は入力の番号。`OpLie[OpLie[1, 2], 3]` は `[[x₁, x₂], x₃]`。
- 生成元は対称性 `g[x, y] = ±g'[y, x]` と次数を持つ。木は 3.3 と同じく頂点の前順でのテンソル積で、
  規則は三つ(`reference/presented_reference.py` で確認):
  - 入れ替え `g[a, b] = (g の符号)·(−1)^(|a||b|) g'[b, a]`
  - 接ぎ木 `t ∘ₖ x = (−1)^(|x|·D) (葉 k に x)`。D は t の頂点のうち葉 k より後にあるものの次数の和
  - 作用 `t·s` は葉のラベル j を s⁻¹(j) に付け替える(3.1 の規約)
- **shuffle 木**(各頂点で、左の子の最小の葉 < 右の子の最小の葉)が自由対称 operad の基底になる。
- arity n のイデアルは「関係式の 3 つの入力に shuffle 木を入れ、それをさらに shuffle 木に入れたもの」で
  張られる。行簡約で、商の次元(`OperadDimension`)、正規形の基底(`OperadBasis`)、
  正規形への簡約(`OperadReduce`)、恒等式の判定(`OperadZeroQ`)が得られる。
- 標準例と正規形:

  | operad | 関数 | 正規形 |
  |---|---|---|
  | Com | `PresentedCommutativeOperad[]` | 左に寄せた積 |
  | Lie | `LieOperad[]` | 左ノルムの括弧 `[[[1, a], b], …]`((n−1)! 個) |
  | Ass | `PresentedAssociativeOperad[]` | 語(n! 個)。`OpAssWord` で語に直す |
  | Pₙ | `PoissonOperad[n]` | 左ノルムの括弧の積(n! 個) |

- `PoissonOperad[n]` は可換な積 `OpCom`(次数 0)と括弧 `OpLie`(次数 n−1、入れ替えの符号 (−1)ⁿ)を持つ。
  n = 1 が Poisson operad、n = 2 が Gerstenhaber operad で、n ≥ 2 では Pₙ = H_*(Eₙ)。
  関係式は n によらず同じ形に書ける:

  - 結合則 `(12)3 = 1(23)`
  - Jacobi `[[1,2],3] + [[2,3],1] + [[3,1],2] = 0`
  - Leibniz `[12, 3] = 1[2,3] + [1,3]2`

  n による違いは Koszul 符号だけから出る。たとえば `[1,[2,3]]` の正規形は、Lie と P₃ で
  `[[1,2],3] − [[1,3],2]`、Gerstenhaber で `−[[1,2],3] − [[1,3],2]`。
  符号を落として同じ関係式を課すと別の operad になる(次元が 1, 2, 6, 20。正しくは 1, 2, 6, 24)。
- arity k の成分の次数ごとの次元は `(1+t)(1+2t)…(1+(k−1)t)` の係数(t の次数は n−1)で、
  ℝⁿ の k 点の配置空間の Betti 数である。`OperadDimensionsByDegree`。
- 商が operad であること(単位、逐次、並列。並列は符号 `(−1)^(|b||c|)` つき)は、3.3 の
  `DGOperadCheck` がそのまま検査する。
- 射は生成元の行き先で与える(`OperadMorphismQ`)。交換子 `xy − yx` が Lie → Ass を与えること、
  反交換子(Jordan 積)は可換だが結合的でないこと、など。
- Koszul 双対の対の母関数の関係 `f_P(−f_Q(−x)) = x` は `KoszulSeriesQ`(Com と Lie、Ass と Ass)。
- **指標**:`OperadCharacter[op, k]` は、対称群 S_k の op(k) への作用の指標を、巡回型(k の分割)ごと、次数ごとに返す。
  Com(k) は自明表現、Ass(k) は正則表現、Lie(3) は (2, 0, −1)。Poisson operad は正則表現で、次数ごとに分けると分かれる。
- **自由代数**:次数付きベクトル空間 V の上の自由 P-代数の arity k の部分は `P(k) ⊗_(S_k) V^(⊗k)` で、その次元は

  `(1/k!) Σ_σ tr(σ | P(k)) · tr(σ | V^(⊗k))`

  長さ l の巡回置換の V^(⊗l) の上の跡は、V の基底 e にわたる `(−1)^(|e|(l−1)) t^(l|e|)` の和(Koszul 符号)。
  `FreeAlgebraDimensions[op, degrees, kmax]`。Com で対称・外積冪、Ass でテンソル冪、Lie で自由次数付き Lie 代数
  (偶の生成元 2 個で 2, 1, 2, 3、奇の生成元 2 個で 2, 3, 2, 3)。`reference/approximation_reference.py` で確認。

### 3.5 Barratt–Eccles operad(E∞)と Eₙ の段

E∞ operad の、計算できる具体的なモデル(``Operadica`BarrattEccles` ``)。`reference/einfinity_reference.py` で確認。

- arity r、次数 d の元は語の列 `{w0, …, wd}`。語は 1..r の置換を並びとして書いたもので、隣り合う語は異なる。
  次数 0 は語の operad(3.1 の `WordOperad`、結合 operad)そのものである。
- 微分は `d{w0..wd} = Σᵢ (−1)ⁱ {w0, …, wi を除く, …, wd}`。対称群は文字の付け替え `(w·s)ₖ = s⁻¹(wₖ)`。
- 合成は、二つの列の shuffle(格子路)にわたる和で、路の各点では語の代入。符号は shuffle の符号。
  `DGOperadCheck` が単位・逐次・並列(Koszul 符号つき)・d² = 0・Leibniz 則を検査する。
- E(r) のホモロジーは次数 0 に 1 次元だけ(Com の分解)。r = 2, 3 の低い次数で確認している。
- **Eₙ の段**(Berger):文字の対の相対順序が列に沿って変わる回数が、どの対でも n 未満である元が F_nE をなす。
  F₁E は結合 operad、F_nE は Eₙ operad。`BarrattEcclesLevel`、`BarrattEcclesFiltration`、`BarrattEcclesBetti`。
  F_nE(k) の Betti 数は Pₙ(k) の次数ごとの次元に一致する:F₂E(3) で 1, 3, 2、F₃E(3) で 1, 0, 3, 0, 2。
  参照実装では F₂E(4) の 1, 6, 11, 6 と F₄E(3) も確認した。
- arity 2 の元 `eᵢ = {{1,2},{2,1},{1,2},…}`(`HigherCupElement[i]`)は F_(i+1) にある。
- table reduction(Berger–Fresse)は surjection の複体への鎖写像で、`eᵢ ↦ (1,2,1,2,…)`。
  `TableReduction`、`SurjectionDifferential`。
- **区間への作用**:区間の鎖複体 N(v₀, v₁, e)に対し、次数 m の元 s の作用 `s·e ∈ N^(⊗r)` を table reduction で与える。
  語を行に切り(行の最後の文字は後でもう一度現れる)、最後の行の位置 k を選ぶ。k より前の文字は v₀、
  後の文字は v₁、k の文字と各行の最後の文字は e を受け取る。符号は(行末の文字の列, k の文字)の置換の符号。
  `IntervalCoaction`。
- **立方体への作用**:n 次元立方体は区間の n 個のテンソル積。`0 = i₀ ≤ … ≤ iₙ = d` にわたって、
  `{w_(i_(m−1)), …, w_(i_m)}` を m 番目の辺に作用させて掛け合わせる(Koszul 符号つき)。`CubeCoaction`。
  項は `{係数, {row₁, …, row_r}}` で、rowⱼ は方向ごとに 2(j 番目の因子がその方向に伸びる)、
  1(上端にいる)、0(下端にいる)を持つ。

**無順序の配置**(`reference/braidgroup_reference.py` で確認)。対称群 S_k の F_nE(k) への作用は自由なので、
余不変(軌道)の複体は、k 個の無順序の little n-cubes の空間 C_n(k)/S_k のホモロジーを計算する。
これは「1 点の上の自由 Eₙ-代数」の arity k の部分である。軌道の代表は最初の語が恒等置換である元で取る
(`BarrattEcclesOrbits`、`BarrattEcclesOrbitHomology`)。

- k = 2 では n−1 次元の実射影空間のホモロジー(n = 2 で S¹、n = 3 で Z, Z₂, 0、n = 4 で Z, Z₂, 0, Z)。
- n = 2 では C₂(k)/S_k は braid 群 Br_k の分類空間で、ホモロジーは braid 群のホモロジーである。
- operad 全体(n = ∞)では対称群のホモロジー。次数を打ち切って低い次数を計算する。H₁(S_k) = Z₂。
- **Fuks–Vainshtein の複体**:n = 2 にはずっと小さい複体がある。cell は k の composition `(n₁, …, n_s)`
  (点が s 本の縦線の上に n₁, …, n_s 個ずつ載っている配置)で次数は k − s、余境界は隣り合う 2 本の線を合わせる:

  `δ(n₁, …, n_s) = Σⱼ (−1)^(j−1) [nⱼ + nⱼ₊₁ ; nⱼ] (…, nⱼ + nⱼ₊₁, …)`

  係数は q = −1 での Gauss 二項係数で、a, b がともに奇数なら 0、それ以外は `Binomial[⌊(a+b)/2⌋, ⌊a/2⌋]`。
  `BraidGroupCohomology[k]`、`BraidGroupHomology[k]`(双対の複体)。cell は 2^(k−1) 個しかない。
- 結果(k ≤ 8):H₀ = H₁ = Z、それより上はねじれだけ。Br₄ で Z, Z, Z₂, 0。Br₆ で Z, Z, Z₂, Z₂, Z₃, 0。
  Br₈ で Z, Z, Z₂, Z₂, Z₆, Z₃, Z₂, 0。F₂E(k) の軌道の複体による計算(k = 3。参照実装で k = 4)と一致する。

### 3.6 反復 bar 構成と Eilenberg–MacLane 空間

delooping の、計算できる具体的なモデル(``Operadica`BarConstruction` ``)。`reference/bar_reference.py` で確認。

有限アーベル群 A = Z_N1 × … × Z_Nr の群環 Z[A] の n 重 bar 構成 Bⁿ は鎖複体で、そのホモロジーは
Eilenberg–MacLane 空間 K(A, n) = BⁿA(ホモトピー群が次数 n の A だけである空間)の整数係数ホモロジーである。

- 生成元:レベル 0 は A の 0 でない元(整数のリスト、次数 0)。レベル n は、レベル n−1 の生成元を文字とする
  語 `BarWord[x1, …, xm]`(m ≥ 1)で、`[x1|…|xm]` と書く。次数は `Σ(deg xᵢ + 1)`。
  `[a‖b]` は `[[a]|[b]]`(B² の次数 4 の元)、`[a|||b]` は `[[[a]]|[[b]]]`(B³ の次数 6 の元)。
- 積:レベル 0 は群の和(0 になる項は落とす。正規化した複体)。レベル n は shuffle 積で、
  文字の次数を deg + 1 として Koszul 符号をつける。結合的で、次数付き可換。`BarProduct`。
- 微分:`d[x1|…|xm] = −Σᵢ (−1)^(e_(i−1)) […|d xᵢ|…] + Σᵢ (−1)^(eᵢ) […|xᵢ·x_(i+1)|…]`、`eᵢ = Σ_(j≤i)(deg xⱼ + 1)`。
  レベル 1 では両端の項 `[x2|…|xm] + (−1)^m [x1|…|x_(m−1)]` が加わる。
  レベル 1 は群ホモロジーの複体で、`d[a|b] = [b] − [a+b] + [a]`。`BarDifferential`。
- d は積の導分である。可換な dg 代数の bar 構成はまた可換な dg 代数になるので、bar 構成を繰り返せる。
  群が可換であることはここで使う(非可換な群は 1 回しか deloop できない)。
- 懸垂 `x ↦ [x]`(`BarSuspension`)はレベルと次数を 1 上げ、`d[x] = −[dx]`。
- `BarHomology[orders, n, k]` は H_k(K(A, n)) を巡回群の直和として返す(`{4}` は Z₄、`{2, 4, 4}` は Z₂ + Z₄ + Z₄)。

  | | H_n | H_(n+1) | H_(n+2) |
  |---|---|---|---|
  | K(Z_N, 1) | Z_N | 0 | Z_N |
  | K(Z_N, 2) | Z_N | 0 | Z_(N·gcd(2,N)) |
  | K(Z_N, n)、n ≥ 3 | Z_N | 0 | Z_gcd(2,N) |

  N = 2, 3, 4 と n ≤ 4 で確認している(参照実装では n ≤ 3 で N ≤ 6)。Z₂ × Z₂ では H₄(K(A, 2)) = Z₂ + Z₄ + Z₄。

**単体的集合としての K(A, n)**:k-単体は、頂点 0, …, k の単体の上の A 値 n-cocycle、つまり
単体の上の平坦な n-form ゲージ場である(`EMSimplex[k, values]`。values は n 次元の面の上の値)。
面写像は場の制限、退化写像は辺をつぶす写像による引き戻しで、三角形分割された空間の上の
平坦な n-form ゲージ場は、K(A, n) への単体写像と同じものである。

- `EilenbergMacLaneHomotopy`:Moore 複体から計算したホモトピー群の位数。次数 n で |A|、ほかは 1。
- `EilenbergMacLaneHomology`:退化していない単体の鎖複体のホモロジー。bar 構成のホモロジーと一致する。
  K(Z₂, 2) は次元 4 と 5 に退化していない単体を 41 個と 768 個持ち、H₄ = Z₄。
- `EilenbergMacLaneCycles`:cycle の、整数の上での基底。
- **ループ空間の側**(有理係数):球面の楔 X = ∨S^(dᵢ)(dᵢ ≥ 1)に対し、ΩΣⁿX の有理ホモトピーは次数 dᵢ+n−1 の
  生成元の上の自由次数付き Lie 代数(Hilton–Milnor)で、ΩⁿΣⁿX の有理ホモロジーは、それを n−1 だけ下げたものの上の
  自由次数付き可換代数である(Milnor–Moore)。`FreeLieDimensions`(PBW から)、`LoopSuspensionDimensions`。
  Ω²S⁴ は次数 2 の多項式類と次数 5 の外積類、Ω³S⁴ は次数 1 の外積類と次数 4 の多項式類。
- **ループ空間の側**(Z₂ 係数、n = 2):次数 d ≥ 1 の球面 S^d に対し、Ω²S^(d+2) の Z₂ 係数ホモロジーは
  x, Qx, QQx, … の上の多項式代数である(Kudo–Araki)。x は重み 1・次数 d、作用素 Q は重みを 2 倍にし、次数 m を 2m+1 にする。
  `KudoArakiDimensions[d, kmax]`。Ω²S³ の生成元は次数 1, 3, 7, …。
- K(A, n) の k-単体の上の、1 を法とする値を持つ関数 w が cocycle であること(退化した単体の上で 0、
  (k+1)-単体の面にわたる交代和が 0)を `CharacteristicCocycleQ` が検査する。そのような w は、
  平坦な n-form ゲージ場の、k 次元での位相的作用である。`CharacteristicClassOrder` は、その類の
  H^k(K(A, n); U(1)) での位数を、cycle の基底の上の値から求める。

### 3.7 点付き Eₙ モノイダル圏

単純対象は有限アーベル群の元(整数のリスト)。データは associator `w[a, b, c]` と
braiding `c[a, b]`。通常の圏では E₁ = モノイダル、E₂ = braided、E₃ 以上 = symmetric。

規約は Eilenberg–MacLane のアーベル 3-コサイクル(Joyal–Street の形):

- 五角形 `w(b,c,d) − w(a+b,c,d) + w(a,b+c,d) − w(a,b,c+d) + w(a,b,c) = 0`
- 六角形1 `w(b,c,a) + c(a,b+c) + w(a,b,c) = c(a,c) + w(b,a,c) + c(a,b)`
- 六角形2 `−w(c,a,b) + c(a+b,c) − w(a,b,c) = c(a,c) − w(a,c,b) + c(b,c)`
- ゲージ変換 `w' = w + δf`、`c'(a,b) = c(a,b) + f(b,a) − f(a,b)`
- 不変量:spin `q(a) = c(a,a)`、相互 braiding `b(a,b) = c(a,b) + c(b,a)`
- `MugerCenter` は相互 braiding がすべて自明な対象のリスト(braiding のデータだけから計算する)。
  `ModularQ` は「braided な圏であって(五角形と六角形が成り立ち)、Müger 中心が単位対象だけ」のとき True。
  公理を満たさないデータでも相互 braiding は非退化になりうる(`ZNAnyons[5, 3]` は五角形を満たさない)ので、
  公理の検査を含めている。

braid 群の作用:右に寄せた積 `a₁(a₂(a₃…))` の上で、生成元 σᵢ の位相は
`−w(a,b,x) + c(a,b) + w(b,a,x)`(x は後ろに続く対象の積。最後の 2 つでは `c(a,b)` だけ)。
σᵢ を 2 回かけると相互 braiding になる。点付きの圏では braid 関係式は五角形から従い、
六角形は「積を越える braiding は braiding の合成である」という主張にあたる。`BraidPhase`、`BraidRelationQ`。
`BraidPathPhase[cat, word, braid]` は braid(整数のリスト。−i は σᵢ の逆)の位相で、word の右寄せの積から、
並べ替えた word の右寄せの積への位相である。ゲージ変換では、位相は道の両端だけで決まる量だけ変わる。
したがって pure braid(word が元に戻る braid)の位相は不変で、a と b の 1 回の入れ替えは `f(b, a) − f(a, b)` だけ変わる。

標準例:`ZNAnyons[n, p]`(`w = p·a·carry(b,c)/2`、`c = p·a·b/(2n)`。n が偶数か p が偶数のとき成立)、
`VecZN[n, k]`(H³(Z_n, U(1)) の代表)、`DoubleZN[n]`、`ToricCode[]`、`Semion[]`、`SuperVec[]`。

**U(1) Chern–Simons 理論の線**(`ChernSimonsAnyons[k]`。`reference/encategory_reference.py` で確認):level k では電荷 j の線の spin が `j²/2k` である。

- k が偶数なら Z_k の上の `ZNAnyons[k, 1]` で、modular。
- k が奇数なら `j²/2k` は 2k を法としてしか定まらず、Z_(2k) の上の `ZNAnyons[2k, 2]` になる。Müger 中心は {0, k} で、線 k は spin 1/2 の fermion である。
  modular でないことが、理論が spin 構造に依ることの圏の側の形である。
- **分解**(`ChernSimonsSpinSplitQ`):k が奇数のとき、電荷を `j = 2l + kε`(l は k を法とし、ε = 0, 1)と書くと、spin は `2l²/k + ε/2`、
  相互 braiding は `4ll′/k` になる。つまり `U(1)_k = ZNAnyons[k, 4] ⊠ SuperVec` で、`ZNAnyons[k, 4]` は modular。
  点付きの braided な圏は spin(二次形式)で決まるので、比べているのは spin と相互 braiding である。
- **fermion condensation**(`ChernSimonsFermionCondensationQ`):同じ圏は、level 4k の理論 `ZNAnyons[4k, 1]`(偶数 level。格子の作用がある)の中で、
  fermion である線 2k と相互 braiding が自明な線(電荷が偶数の線)のなす部分でもある。線 2i が level k の線 i にあたる。
  arXiv:2401.09597 が奇数 level を作るのに使う手続きの、圏の側の形である。

圏のデータとしては「bosonic な理論に spin TQFT {1, ψ} を掛けたもの」になっているが、格子の上では直積にはならない:fermion ψ は電荷 k の Wilson line
そのもので、ゲージ場に結びついている。格子の側の障害、三次元トーラスの上でそれを消す符号、その局所的な式(Gu–Wen 型の Grassmann 積分)は 3.9 節にある。

### 3.8 cochain

- `Cochain[p, f]`:cell `LCell[x, s]` 上の値が `f[x, s]` の p-cochain。
  `f` が未定義のシンボルなら「一般の cochain」になる。
- `Coboundary[c]`、`Cup[a, b]`(組み込みの `Cup`。`a ⌣ b` と入力できる)、
  `HigherCup[i][a, b]`、和、スカラー倍。
- `CochainValue[c, x, s]` で cell 上の値に展開する。
- **周期的な格子の上では、すべての cell の値を配列でまとめて評価できる**(`CochainArray[c, dims]`。`reference/array_reference.py` で確認)。
  結果は `ArrayCochain[p, dims, data]` で、data は「方向の組 s → 大きさ dims の配列」の Association、配列の位置 x + 1 の成分が cell (x; s) の上の値である。
  x + μ̂ での値は、配列を μ 番目の階層で 1 つ回したものなので、δ、∪、∪ᵢ、`LocalOperation` は `CochainValue` と同じ式を配列全体に対して計算する。
  - `CochainValue` は式の木を cell ごとにたどるので、入れ子の深い式(`F∪F` の F が `δa − 2πn` であるなど)では同じ部分を何度も評価する。
    配列では部分式ごとに 1 回で、手間は site の数に比例する。
  - `ArrayCochain` は cochain の式の 1 つで、`Coboundary`、`Cup` などにそのまま入れられ、`CochainValue` で値を読める。
    `ArrayCochain` を含む式の `CochainIntegrate` は配列の上で計算する。
  - 成分は厳密な数、記号、機械精度の数のどれでもよい。式の中の `Cochain[p, f]` は基点 `0 ≤ x < dims` で表にして、周期的に延ばす。
  - 確かめていること:辺の長さが等しくない格子(2×3、2×3×4、3×2×2、2×3×2×3)で、すべての次数の δ、∪、∪ᵢ と、
    項を乱数で決めた `LocalOperation`(arity 2 と 3)が、cell ごとの値と一致する。
  - `ArrayCochain` は配列から直接組み立ててもよい(シミュレーションの link の角度など)。形が正しいか(方向の組ごとに 1 つ、大きさ dims の配列)は
    `ArrayCochainQ` で確かめられる。
  - 配列は数値を入れたあとの評価のためのもので、記号的な操作(`CochainExpand`、`GaugeVariation`)は `ArrayCochain` に対応していない。
    恒等式の証明(`CochainZeroQ` の記号的な基点での検査)は、これまでどおり式の上で行う。
- `CochainExpand` で多重線形に展開し(δ² = 0 を使う)、`GaugeVariation` でゲージ変分を出し、
  `TotalDerivativeQ` で全微分であることを確かめる。
- **補正項の探索**(`CochainLinearSolve[target, {c1, …, cr}, d]`。`reference/correction_reference.py` で確認):
  `target = x₁c₁ + … + x_r c_r` が cochain の恒等式になる係数を探す。記号的な基点での値を一般の cochain の値の多項式として展開し、
  単項式ごとの係数を比べた線形方程式を解く。解があるか、一意か、解の 1 つを返す。係数は式の中のパラメータ(k、π)に依ってよい。
  - 候補に「原始関数の候補の余境界」と「補正項の候補の変分」を並べると、補正項と全微分を同時に求めることになる。
  - 例:modified Villain の Chern–Simons から ∪₁ の項を除いたラグランジアンのゲージ変分は、
    `δλ∪₁δn`、`δ(λ∪δa)`、`δ(λ∪n)`、`δ(δλ∪₁n)` の結合として一意に `(k/2, k/4π, −k, k/2)` と書ける。
    最初の係数が「補正項は `−(k/2) a∪₁δn`」を意味し、残りが 5 節の全微分である。候補から `δλ∪₁δn` を外すと解がない(補正項なしでは不変にできない)。
  - (A3) そのものも、3 つの ∪₁ の項の一意な結合として出る。符号を取り違えた左辺には解がない。
  - 候補は人が与える。∪ᵢ と E∞ の演算から候補を自動的に並べること、単体の上で解くことはまだない。
- `LocalOperation[f, d][a1, …, ar]`:局所的な多重線形演算。n 次元の cell 上の値は、`f[n]` の項
  `{係数, {row₁, …, row_r}}` についての `係数 × ∏ⱼ aⱼ(x + shiftⱼ; Sⱼ)` の和(row の読み方は 3.5 と同じ)。
  ∪ も ∪ᵢ もこの形で、6 節の E∞ operad の作用はこれで表す。
- **cup 積のほかの規約と、その間のホモトピー**(v0.63.0。`DisplacedCup[eps][a, b]`、`CupHomotopy[eps, mu][a, b]`、`InterpolatedCup[chi, eps, mu][a, b]`。`reference/cupconvention_reference.py` で確認):
  格子の cochain は、方向ごとの 1 次元の cochain のテンソル積である。1 次元には積が 2 つあり(関数 f と 1-cochain a について `f(x)a(x)` と `f(x+1)a(x)`。逆の順では `a(x)f(x+1)` と `a(x)f(x)`)、
  同じ link の上の 2 つの 1-cochain の積(1 次元の ∪₁)が、その間のホモトピーになる。方向ごとにどちらの積を使うかを符号の列 `eps` で選ぶと、d 次元で 2^d 個の cup 積ができる。
  - `DisplacedCup[eps]`:どの項でも、b の cell の中心は a の cell の中心から `(eps_1, …, eps_d)/2` だけずれている。`{1, …, 1}` が `Cup`、`{−1, …, −1}` は逆の順の積 `(−1)^{pq} b∪a` である。
    どれも Leibniz 則を満たす。1 つの方向の符号を変えたものは、その方向の鏡映で移したものである。3 次元で cube の上の和を取ると、v0.47.0 の Chern–Simons 項の式(3.9 節)になる。
  - `CupHomotopy[eps, mu]`:`eps` と、方向 μ の符号だけを変えた `eps′` について、`a∪_{eps′}b − a∪_{eps}b = δH(a, b) + H(δa, b) + (−1)^p H(a, δb)`。
    H(a, b) の次数は p + q − 1 で、cell の上では a と b の両方が μ の向きに伸び、ほかの方向は `DisplacedCup[eps]` と同じように分ける。
    `{1, …, 1}` から、方向 d、d − 1、…、1 の順に符号を変えていくと、d 個のホモトピーの和は `(−1)^{p+q} a∪₁b` になる(逆の順では別の cochain)。
    つまり `HigherCup[1]` は、∪ から逆の順の積までを 1 方向ずつたどったものである。
  - `InterpolatedCup[chi, eps, mu]`:0-cochain χ について `F(a, b) = (1 − χ)(a∪_{eps}b) + χ(a∪_{eps′}b) + δχ∪H(a, b)`。χ = 0 のところでは `∪_{eps}`、χ = 1 のところでは `∪_{eps′}` で、
    **どの χ でも Leibniz 則を満たす**。`F(a, b) = a∪_{eps}b + δ(χH(a, b)) + χH(δa, b) + (−1)^p χH(a, δb)` と書けるからである(χ で切り取ったホモトピーの「境界」を足したもの)。
    3 次元の作用 `Σ F(A, δA)` はゲージ不変で、`∪_{eps}` の作用との差は `Σ χ H(δA, δA)`、つまり場の強さの局所的な項である。
    規約を何度か変えるときは、それぞれの項 `δ(χ_k H_k) + χ_k H_k δ` を足せばよい。Xu–Chen の Fig. 21 との比較は 3.9 節。
  - 考え方:2 つの cup 積は鎖写像としてホモトピックである(どちらも、同じ E∞ 構造の 2 項演算の取り方)。ホモトピーがあれば、それを場所ごとに切り取って、場所に依る積が作れる。
    2 つの方向 μ、ν を順に変えて元に戻る 4 つのホモトピーの和は閉じていて、次数 −2 の演算 K(a と b が μ、ν の両方に伸びる)の境界 `δK(a, b) − K(δa, b) − (−1)^p K(a, δb)` になる(参照実装だけ)。
  - 実装:`DisplacedCup` と `CupHomotopy` は `Cochain[n, f]` を、`InterpolatedCup` はそれらの式を返す。`LocalOperation` は cell の中での方向の順番しか見ないので、方向の番号に依るこれらの積は書けない。
    配列での評価は、基点ごとに f を呼ぶ一般の方法になる(大きい格子では遅い)。
  - 確かめたこと:参照実装(乱数の整数の cochain)で、Leibniz 則(d = 2、3、4 のすべての eps、p、q。344 通り)、鏡映とホモトピーの式(1248 通りずつ)、∪₁ との一致(28 通り)、
    4 つのホモトピーの和(511 通り)、F の Leibniz 則(乱数の整数の χ。288 通り)、作用のゲージ不変性と差の式(12 通り)。
    Wolfram Language のテストでは、一般の cochain(χ も一般)と記号的な基点で、恒等式として確かめる(3 次元。(p, q) = (1, 2) は 4 次元)。
  - 確かめていないこと:次数 −2 の K は Wolfram Language にない。単体の上の同じ構成(単体の cup 積には方向ごとの規約がない)は考えていない。
- **単体の上でも同じ式を評価できる**(``Operadica`Simplicial` ``)。`SimplexValue[c, {v0, …, vn}]` は、
  cochain の式 c を頂点が順序づけられた単体の上で評価する。一般の cochain `Cochain[p, f]` の値は `f[{v0, …, vp}]`。
  `SimplexCochainZeroQ`、`SimplexCochainEqualQ` は恒等式を単体 {0, …, p} の上の 1 回の評価で確かめる
  (頂点に順序のついたすべての単体複体での証明)。規約は 5 節。

### 3.9 Villain 形式の U(1) ゲージ場と Deligne–Beilinson 積

可換なゲージ場を、格子の上の微分コホモロジーとして扱う(``Operadica`Villain` ``、`reference/villain_reference.py` で確認)。
Wilson 流の link 変数ではなく cochain の組を基本の対象にし、作用は cochain の演算で組み立てる。

次数 p の Villain 場は組 `A = (a, n)`(`VillainField[a, n]`):a は実数値の p-cochain(接続)、n は整数値の (p+1)-cochain(flux)。

- 曲率 `F = δa − 2πn`(`VillainCurvature`)
- ゲージ変換 `a → a + δλ`(`VillainGaugeTransform`)
- 大きいゲージ変換 `a → a + 2πm`、`n → n + δm`(m は整数値の p-cochain。`VillainLargeGaugeTransform`)

どちらの変換でも F は変わらない。`δn = 0`(monopole がない)の場を平坦と呼ぶ。作用の中では Lagrange 乗数で課す。

**Deligne–Beilinson 積**(`DeligneProduct`):次数 p の `A = (a, n)` と次数 q の `B = (b, n′)` の積は、次数 p+q+1 の Villain 場

`A ∗ B = ( a∪F_B/2π + (−1)^p n∪b ,  −n∪n′ )`

である。一般の cochain について次が厳密に成り立つ(立方格子と単体の両方。δn、δn′ を含む項は平坦な場で消える):

- 曲率 `F(A∗B) = F_A∪F_B/2π + (−1)^p (δn∪b − a∪δn′)`
- A のゲージ変換 λ:接続が `δ(λ∪F_B/2π) + (−1)^(p−1) λ∪δn′` だけ変わる
- B のゲージ変換 μ:接続が `−δ(n∪μ) + δn∪μ` だけ変わる
- A の大きいゲージ変換 m:接続が `2π(−m∪n′) + (−1)^p δ(m∪b)`、flux が `δ(−m∪n′) + (−1)^p m∪δn′` だけ変わる
- B の大きいゲージ変換 l:接続が `2π(−1)^p n∪l`、flux が `(−1)^p (δ(n∪l) − δn∪l)` だけ変わる

したがって、平坦な場の積はゲージ同値類の上で定まる(積の側でもゲージ変換と大きいゲージ変換になる)。

**作用**:

- BF 理論(相互 Chern–Simons)のラグランジアンは積の接続そのもの:`A ∗ B` の接続は `a∪δb/2π − a∪n′ − n∪b`。
  大きいゲージ変換での変化は 2π × 整数 cochain(と全微分)なので、level は整数でよい。
- Chern–Simons 理論は積の半分に ∪₁ の補正を加えたもの(`VillainChernSimons[k][A, φ]`):

  `(k/2)·(A ∗ A の接続) − (k/2) a∪₁δn + φ∪δn`

  これは arXiv:2303.06160 式 (17) の modified Villain のラグランジアン(``Operadica`Gauge` `` の `ModifiedVillainCS`)と一致する。
  「半分」を取るので大きいゲージ変換での変化は kπ × 整数 cochain になり、そのままでは level k は偶数に限られる(5 節の恒等式。奇数 level は下の小節)。
  ∪₁ の項は、n が平坦でないときにもゲージ不変にするための補正である。

**積の次数付き可換性**(`DeligneSwapGauge`、`DeligneSwapDefect`):連続理論の Deligne–Beilinson 積は次数付き可換で、
`A∗B` と `ε B∗A`(`ε = (−1)^((p+1)(q+1))`)はゲージ変換で移り合う。格子では、`s = (−1)^(p+q)` として、一般の cochain について

- 接続の差 `(A∗B) − ε(B∗A) = δλ + 2πm − s F_A∪₁F_B/2π + (−1)^q (a∪₁δn′ − δn∪₁b)`
- flux の差 `(A∗B) − ε(B∗A) = δm − s (δn∪₁n′ − (−1)^p n∪₁δn′)`
- `λ = ((−1)^p a∪b − (−1)^q F_A∪₁b)/2π − s a∪₁n′`、`m = s n∪₁n′`(`DeligneSwapGauge[A, B]` が `{λ, m}` を返す)

が厳密に成り立つ。λ がゲージ変換、m が大きいゲージ変換である。ホモトピーは ∪₁、つまり ∪ の 2 つの因子を入れ替える
E∞ operad の演算(E₂ の段)で、式は 5 節の (A3) から従う。

- `−s F_A∪₁F_B/2π`(`DeligneSwapDefect`)はゲージ不変な局所項で、ゲージ変換ではない。微分形式の ∧ は厳密に次数付き可換なので、
  連続理論には対応する項がない。cochain の ∪ が可換でないことから出る項で、A か B の曲率が 0 なら消える。
- 例:BF 理論の 2 つの書き方 `a∪δb` と `b∪δa`(p = q = 1、ε = 1)の差は、平坦な flux について `δλ + 2πm − F_A∪₁F_B/2π`。
  作用としては、2π × 整数と、片方の曲率が 0 なら消える項だけ違う。

**θ 項と Witten 効果**(`VillainThetaTerm`、`VillainWittenTerm`):次数 p の場の 2p+2 次元での θ 項は `(θ/8π²) F∪F`
(p = 1 が 4 次元の U(1) ゲージ場)。F だけで書けるので、monopole があっても、ゲージ変換と大きいゲージ変換で厳密に不変である。
一般の cochain について

`(θ/8π²) F∪F = (θ/4π) F(A∗A) + W`、`W = −(−1)^p (θ/4π)(δn∪a − a∪δn)`

が成り立つ(曲率の恒等式で B = A と置いたもの)。`F(A∗A) = δ(A∗A の接続) + 2π n∪n` である。

- monopole がなければ(δn = 0)W = 0 で、`(θ/8π²) F∪F = (θ/2) n∪n + 全微分`。閉じた格子の上の位相電荷は `(1/2) Σ n∪n`。
- 四次元トーラスの上で flux が z(`THooftFluxCochain`)のとき、位相電荷 `(1/8π²) Σ F∪F` は接続 a に依らず
  Pfaffian `z₁₂z₃₄ − z₁₃z₂₄ + z₁₄z₂₃` に等しい。整数なので、トーラスの上で θ の周期は 2π。
- **Witten 効果**:W は接続 a と monopole のカレント δn の結合である。ゲージ変換 `a → a + δλ` で W は
  `−(θ/4π) δ(δn∪λ − (−1)^p λ∪δn)` だけ変わる。大きさ θ/2π の電荷が δn の上にあるときの変化で、
  a の左に置いた δn と右に置いた δn が半分ずつ担う。

**Villain 場は differential cochain である**(`DifferentialCochain`、`VillainDifferentialCochain`):Villain 場は、
Hopkins–Singer の differential cocycle の、微分形式を実 cochain に置き換えたものである。
次数 k の differential cochain は三つ組 `x = (c, h, ω)`:c は整数値の k-cochain、h は実数値の (k−1)-cochain、ω は実数値の k-cochain。

- 余境界 `d(c, h, ω) = (δc, ω − c − δh, δω)`(`DifferentialCoboundary`)。`d² = 0`。
- 積 `x·y = (c₁∪c₂, (−1)^k₁ c₁∪h₂ + h₁∪ω₂, ω₁∪ω₂)`(`DifferentialProduct`)。結合的で、
  Leibniz 則 `d(x·y) = dx·y + (−1)^k₁ x·dy` が成り立つ(どちらも一般の成分について、立方格子と単体で厳密)。

次数 p の Villain 場 `A = (a, n)` は、次数 p+1 の differential cochain `T(A) = (−n, a/2π, F/2π)` である。

| Villain 形式 | differential cochain |
|---|---|
| 曲率の定義 `F = δa − 2πn` | `dT(A)` の中央の成分が 0(`δh = ω − c`) |
| monopole がない(`δn = 0`) | `dT(A) = 0`(cocycle)。一般には `dT(A) = (−δn, 0, −δn)` |
| ゲージ変換 λ、大きいゲージ変換 m | `d(−m, −λ/2π, 0)` を足す |
| Deligne–Beilinson 積 `A∗B` | `T(A)·T(B)`(flux が平坦なら `T(A∗B)` に一致) |

- 整数の場 n は、位相を実数に持ち上げるための補助変数ではなく、differential cocycle の整数部分 c(Chern 類の代表)である。
  modified Villain の拘束 `δn = 0` は cocycle 条件で、n についての和は位相的なセクターの和と 2π 周期性の両方を担う。
- 上に並べた積の恒等式(曲率、ゲージ変換と大きいゲージ変換での変化)は、Leibniz 則 1 本から従う。
  たとえば `(x + dξ)·y = x·y + d(ξ·y) − (−1)^|ξ| ξ·dy`。
- flux が平坦でないとき、`T(A)·T(B)` と `T(A∗B)` は第 3 成分だけが違い、差は `d(T(A)·T(B))` の中央の成分(δn、δn′ を含む項)である。
- 3 つ以上の場の積は結合的なので、括弧の付け方に依らない(flux が平坦なとき。Villain 場としては δn′ などを含む項だけ違う)。
- **可換性のホモトピー**(`DifferentialSwapHomotopy`):一般の成分について

  `x·y − (−1)^(k₁k₂) y·x = dH(x, y) + H(dx, y) + (−1)^k₁ H(x, dy)`

  `H(x, y) = ( s c₁∪₁c₂ , (−1)^k₁ h₁∪h₂ − (−1)^k₂ ω₁∪₁h₂ − (−1)^(k₁+k₂) h₁∪₁c₂ , s ω₁∪₁ω₂ )`、`s = (−1)^(k₁+k₂+1)`

  が成り立つ。Villain 場の上では `H(T(A), T(B)) = (−m, −λ/2π, 欠損/2π)` で、上の λ、m、`F_A∪₁F_B` の項は H の 3 つの成分である。
  ゲージ変換は第 3 成分が 0 の differential cochain の余境界なので、H の第 3 成分 `s ω₁∪₁ω₂` がゲージ変換に入らない部分になる。
  連続理論では ω は微分形式で、∧ が厳密に次数付き可換だから、この成分は現れない。

**量子化との照合**(arXiv:2303.06160、arXiv:2401.09597 に対して。`ChernSimonsZeroModeCount`、`StaggeredMomentumCount`):

- **零モード**:三次元トーラス(辺の長さ L₁, L₂, L₃、V = L₁L₂L₃)の上の二次形式 `Σ a∪δa` は、閉じた 1-cochain
  (ゲージ変換と平坦な接続、V + 2 次元)のほかに零モードを持つ。その数は、`p₁ + p₂ + p₃ = π` を満たす運動量 1 つにつき 2 個で、
  lcm(L₁, L₂, L₃) が偶数なら `2V/lcm`、辺がすべて奇数なら 0 である(行列の階数から数える。参照実装で 10 通りの格子)。
  arXiv:2303.06160 の staggered な対称性の零モードで、framing のない Wilson loop が落ちることの原因である。
  同じ数え方を二次元の空間格子ですると `L₁L₂/lcm(L₁, L₂) = gcd(L₁, L₂)` になり、
  正準量子化(arXiv:2401.09597)で非局所的な拘束が現れる運動量の数と同じ形である。辺がすべて奇数なら、拘束そのものがない。
- **大きいゲージ変換の代数**:5 節の大きいゲージ変換の恒等式の全微分の項 `B(m; a) = −(k/2) m∪a` は

  `B(m + m′; a) − B(m; a + 2πm′) − B(m′; a) = kπ m∪m′`

  を満たす。arXiv:2401.09597 の大きいゲージ変換の演算子の合成則 `U[m]U[m′] = U[m+m′] exp(ikπ Σ m∪m′)` と同じ形である。
  その対称部分は (A3) で `m∪m′ + m′∪m = −δ(m∪₁m′) + δm∪₁m′ − m∪₁δm′` と ∪₁ で書ける。
  k が奇数のときに残る障害がこれで、次の小節で扱う。

**奇数 level:障害と、それを消す符号**(`ChernSimonsLargeGaugeAnomaly`、`SpinStructureSign`、``Operadica`Lattice` `` の `THooftFlux`。`reference/oddlevel_reference.py` で確認)

`Q(x) = x∪x + x∪₁δx` と置く(5 節の Pontryagin 平方 `P(x)` に `2 x∪₁δx` を足したもの。2 を法として P と同じ)。
一般の cochain について、立方格子と単体の両方で次が厳密に成り立つ。

- **inflow**(四次元):Chern–Simons のラグランジアン L の余境界は

  `δL = (k/4π) Q(F) − kπ Q(n) + (ka + δφ)∪δn`

  である。第 1 項は F だけで書けるのでゲージ不変で、monopole がなければ θ = 2πk の θ 項になる。第 3 項は monopole がなければ消える。
  つまり L は θ 項の原始関数に `kπ Q(n)` だけ足りない。k が偶数ならこれは 2π × 整数 cochain で、重み `exp(iS)` には効かない。
  k が奇数なら `π Q(n)` が残る。これは 6 節の fermion の類 `(1/2) P(B)`(B = n mod 2)の 2π 倍である。
- **アノマリー**(三次元):大きいゲージ変換でのラグランジアンの変化(5 節)は `−(k/2) δ(m∪a) − kπ q(m, n)` で、

  `q(m, n) = m∪n + n∪m + m∪₁δn + δm∪m`(整数 cochain。`ChernSimonsLargeGaugeAnomaly[m, n]`)

  閉じた格子の上で `exp(iS)` は `(−1)^(k Σq)` 倍になる。
- **q は Q の降下**(四次元):`Q(n + δm) − Q(n) = δq(m, n) + 2 m∪δn`。境界のアノマリーが、内部の項 `kπ Q(n)` の変化で打ち消される。
- **q は大きいゲージ変換の群の cocycle**:`q(m, n) + q(m′, n + δm) − q(m + m′, n) = −δ(m′∪m)`。
  アノマリーを n だけの関数で打ち消せるかどうかが、意味のある問いになる(Wess–Zumino の整合性条件)。
- 2 を法とし全微分を除くと、q は Gu–Wen の形 `m∪δm + δm∪₁n` になる:
  `q(m, n) = m∪δm + δm∪₁n + δ(m∪m + m∪₁n) + 2 (n∪m + m∪₁δn − δm∪₁n)`。
- **level 4k**:`L_k(a, n, φ) = L_4k(a/2, n/2, 2φ)`。level k の理論は、level 4k の理論(偶数 level)で flux を半整数まで許したものである。
  Z₂ の 1-form 対称性をゲージ化したものと読めて、n mod 2 がその 2-form ゲージ場、上の障害がこの対称性のアノマリーにあたる。
  3.7 節の fermion condensation(level 4k の線 2k が fermion)の、格子の作用の側の形である。

三次元トーラス(周期的な立方格子)の上では、次のことを確かめている。

- **障害は実際に現れる**:`Σ q(m, n)` は奇数になりうる。最小の例は、角で出会う 2 本の link `((0,0,0); 1)` と `((1,0,0); 2)` の上で 1、ほかで 0 の m と、n = 0 で、`Σ q = 1`。
  link 1 本では 0。閉じた m(ゲージ変換と平坦な部分)では、閉じた n について Σq は偶数になる。
- **flux**:閉じた整数 2-cochain n は `THooftFluxCochain[z] + δm` と書ける。z は座標平面の上の n の和で、`THooftFlux[n, dims]` が返す。
- **符号**:2 を法として閉じた整数 2-cochain n の上の、±1 に値を持つ関数 z で

  (i) `z(n + δm) = z(n) (−1)^(Σ q(m, n))`   (ii) `z(n + n′) = z(n) z(n′) (−1)^(Σ n∪₁n′)`

  を満たすものを考える。(i) は「k が奇数のとき `exp(iS)·z(n)` が大きいゲージ変換で不変」という条件、
  (ii) は z が ∪₁ の対の二次の精密化であるという条件である。
  - そのような z は 8 個ある。3 つの単位 flux(`THooftFluxCochain`)の上の値 `(s₁₂, s₁₃, s₂₃)` で決まる(`SpinStructureSign[dims, {s12, s13, s23}][n]`)。
  - 2 つの z の比は `(−1)^(Σ α∪n)`(α は 2 を法として平坦な 1-cochain)。8 個は H¹(T³; Z₂) の torsor をなし、連続理論の spin 構造と同じ数え方になる。
  - `z(δm) = (−1)^(Σ δm∪m)`。上の 2 本の link の m では、どの z でも −1 である。可縮な flux の輪でも、格子の上の形によって符号が付く。
  - (μ, ν) 面を貫くまっすぐな flux の管は、どこに置いても符号 s_μν を持つ。
  - 計算は、`n = (代表の flux) + δm` を 2 を法として解き(行簡約)、(i) で代表まで戻す。代表の上の値は (ii) で決める(3 つの代表どうしの ∪₁ の対は 1)。

**境界条件との対応**(`SpinStructureHolonomy`):flux を座標平面の中に制限すると、z は二次元トーラスの spin 構造の二次形式になる。

- 方向 ρ に沿った link の上だけに値を持つ m と、ρ を含む plaquette の上だけに値を持つ n(双対の曲線が ρ に直交する平面の中にある flux)については、
  `m∪n + n∪m + δm∪m = 0` が恒等的に成り立つ。したがって `q(m, n) = m∪₁δn` で、閉じた n では 0 になる:平面の中の変形で z は変わらない。
- その平面の中の flux の上で、z は双対の曲線の類 `(w_a, w_b)`(2 つの方向に巻く回数の偶奇)だけで決まり、

  `z = s_a^(w_a) s_b^(w_b) (−1)^(w_a w_b)`

  である(s_a、s_b はその平面の 2 種類のまっすぐな管の符号)。平面の中で可縮な曲線では 1 になる。
- `z = (−1)^e` と書くと `e(w + w′) = e(w) + e(w′) + w·w′`(w·w′ は交点数)で、e は交叉形式の二次の精密化である。
  Johnson の定理により、これは二次元トーラスの spin 構造と同じもので、e = 1 はその曲線に沿って fermion が周期的であることを意味する。
  3 つの 0 でない類のすべてで e = 1 になるのは、両方向に周期的な(Arf 不変量が 1 の)spin 構造だけである。
- したがって、方向 ρ の境界条件は、ρ に沿ったまっすぐな flux の管の符号で決まる:`s = −1` が周期的、`s = +1` が反周期的。
  `SpinStructureHolonomy[{s12, s13, s23}]` は `{h₁, h₂, h₃} = {−s₂₃, −s₁₃, −s₁₂}`(1 が周期的、−1 が反周期的)を返す。
  `{1, 1, 1}` は 3 方向とも反周期的、`{−1, −1, −1}` は 3 方向とも周期的である。
- 平面の中で可縮でない曲線の上では `z = −(その曲線に沿った holonomy)`、可縮な曲線の上では `z = +1`。閉じた fermion の世界線の符号の形になっている。

**符号の局所的な式:Grassmann 積分**(`GuWenGrassmannSign`。`reference/grassmann_reference.py` で確認)

上の z は条件 (i)・(ii) で特徴づけた関数で、計算には線形方程式を解いている。同じ関数は、Gu–Wen 型の Grassmann 積分として局所的に書ける。

- plaquette は 2 つの立方体の面である:x にあって μ に垂直な plaquette は、立方体 x − e_μ の「前の面」F_μ で、立方体 x の「後ろの面」B_μ である。
- n が奇数の plaquette ごとに、その 2 つの立方体に 1 つずつ Grassmann 変数を置く。
- 立方体 x は、n が奇数の面の変数を **F1, B2, F3, B1, F2, B3** の順に掛けたものを寄与する。n が 2 を法として閉じていれば個数は偶数で、
  立方体どうしの積の順序は効かない。
- plaquette の 2 つの変数の対は、「この順で後ろの slot の変数、前の slot の変数」の順の積に対して重み 1 で積分する。

`σ(n)` は全立方体の積の積分で、変数を対に並べ替える置換の符号である(`GuWenGrassmannSign[dims][n]`)。確かめていること:

- **変数の順序は決まる**:6 つの面の並べ方 720 通りのうち、(ii) を満たす関数を与えるのは 12 通りで、上の順を巡回的に読んだもの
  (向きと出発点の取り方)だけである。そのすべてで (i) も成り立つ(3×3×3 と 3×4×4)。立方体の上の `n∪₁n′` が結ぶ面の対は、
  F1・B2・F3 の中の対と B1・F2・B3 の中の対、つまり角 (1, 0, 1) と (0, 1, 0) に集まる面どうしである。
- **値**:まっすぐな flux の管の上で、どの方向でも、どの長さでも −1(周期的な境界条件での、閉じたまっすぐな fermion の世界線の符号)。
  link 1 本の境界(plaquette 4 枚の輪)で +1、角で出会う 2 本の link の境界で −1。
- **σ は (i)・(ii) を満たす**。したがって k が奇数のとき、重み `exp(iS)·σ(n)^k` は大きいゲージ変換で不変である。
- **8 個の z は、境界条件つきの Grassmann 積分である**:`h = SpinStructureHolonomy[{s12, s13, s23}]` として

  `z(n) = σ(n) · h₁^(平面 x₁ = 0 を貫く flux) · h₂^(…) · h₃^(…)`

  (`GuWenGrassmannSign[dims, h][n]`)。壁 `x_ρ = 0` を世界線が横切るたびに h_ρ(1 が周期的、−1 が反周期的)が掛かる。
  上の「境界条件との対応」は座標平面の中の flux の二次形式から読み取ったものだったが、ここでは局所的な式そのものから出る。
  平面に収まらない配置(2 本の link の例など)の符号も、この式が与える。

確かめたのは三次元トーラスだけである(参照実装で 3×3×3、3×3×4、4×4×4。まっすぐな管は 7 通りの大きさ)。双対格子の三角形分割の上の同じ積分(w₂ の代表が現れる)は、この節の「三角形分割の上の局所的な式」にある。
ここでの式は立方格子の ∪₁ に合わせて順序を探して決めたもので、文献の式(Gu–Wen と Gaiotto–Kapustin の Grassmann 積分。
奇数 level の格子 Chern–Simons については arXiv:2601.04318 と arXiv:2601.15939 の 13.1 節)と項ごとに照合してはいない。

**framing のある Wilson loop**(`VillainFramedWilsonLoop`。arXiv:2303.06160 の IV 節に従う。`reference/wilson_reference.py` で確認)

整数値の 2-cochain b(双対格子の曲線 C̃ の Poincaré 双対)に対して

`W_b(a, n) = (1/2)(a∪b + b∪a) − π b∪₁n`

と置く。`exp(i Σ W_b)` が同論文の式 (33) の framing のある Wilson loop である:`a∪b` と `b∪a` は対角方向にずれた 2 本の電荷 1/2 の線で、
`b∪₁n` はその間を張る n の面である。一般の cochain について次が厳密に成り立つ。

- **背景の flux への応答**:`L_k(a, n − b/k, φ) − π b∪₁n − L_k(a, n, φ) = W_b + (1/2) a∪₁δb − (1/k) φ∪δb`。
  閉じた b を背景場として入れることと、Wilson loop を挿入することは同じである。
- **ゲージ不変性**(閉じた b):ゲージ変換では全微分だけ、大きいゲージ変換では `2π b∪m − π δ(b∪₁m) + π δb∪₁m`、つまり 2π × 整数と全微分だけ変わる。
  `b∪₁n` の項がないと変化は `π(m∪b + b∪m)` で、電荷 1/2 の線 2 本だけでは不変にならない。
- **電荷 k の線は flux のずらしである**:`L_k(a, n, φ) + W_kb(a, n) = L_k(a, n − b, φ) − kπ b∪₁n`(閉じた b)。n は和を取る変数なので、
  k が偶数なら電荷 k の線は自明である(Z_k の 1-form 対称性)。
- **曲線の変形**(閉じた b と n、閉じた格子の上の和):`b → b + δv`、`a → a − (2π/k) v` で

  `Σ [L_k + W_(b+δv)] − Σ [L_k + W_b] = −(π/k) Σ q(v, b) + 2π Σ v∪n`

  ここで q は上の大きいゲージ変換のアノマリーと**同じ cochain** `q(v, b) = δv∪v + v∪b + b∪v + v∪₁δb` である。a のずらしは積分変数の変換なので、
  `⟨W_(b+δv)⟩ = exp(−2πi Σq(v, b)/2k) ⟨W_b⟩`。電荷 c の線(b → cb、v → cv)では位相は `c²/2k` 倍の Σq で、
  3.7 節の線の spin `c²/2k`(`TopologicalSpin[ChernSimonsAnyons[k], {c}]`)である。
- **数**(三次元トーラス):`Σ q(v, 0) = Σ δv∪v` は、v の双対の面の境界が格子の framing について持つ自己絡み数である。link 1 本と、1 点のまわりの link 4 本で 0、
  角で出会う 2 本の link で 1(ねじれ 1 回)。まっすぐな管 b のまわりの link 4 本では `Σ q(v, b) = 2`
  (`Σ v∪b = Σ b∪v = 1`。絡み数 1 で、位相は 1/k)。
- **奇数 level の障害は、電荷 k の線の spin 1/2 である**:c = k と置くと位相は `(−1)^(k Σq)` で、上の「奇数 level」の障害そのものである。
  k が奇数のとき重みには符号 z(n) が掛かり、`z(n) z(n − b) (−1)^(Σ b∪₁n) = z(b)`(Σ b∪₁b は偶数)なので、
  **電荷 k の線の値は、その世界線の Grassmann 積分の符号 z(b) である**:電荷 k の線は fermion で、ねじれ 1 回ごとに −1、
  周期的な方向に巻くまっすぐな線で −1 になる(`z(δv) = (−1)^(Σ q(v, 0))`)。

位相の符号(±)は向きの規約に依る(同論文は重みを `e^(−S)` と書く。ここでは `exp(iS)`)。同論文の背景場のゲージ変換の式 (35)〜(37) のうち、
L を含む Z₂ の項と `δb ≠ 0`(monopole 演算子、開いた線)は扱っていない。正準量子化(arXiv:2401.09597)の側の線の演算子との照合もまだである。

**コンパクトな U(1) の link 変数から**(`VillainFromLinks`、`VillainAdmissibleQ`、`VillainMonopoles`、`UniformFluxLinks`、`VillainChernSimonsPhase`。
`reference/links_reference.py` で確認)

Wilson 流の格子ゲージ理論の配位(link の角度 θ、link 変数は `exp(iθ)`)から Villain 場を作る。次元は任意である。

- `VillainFromLinks[θ, dims]`:a は θ を `[−π, π)` に取り直したもの、F は plaquette の角度 `δa` を `[−π, π)` に取り直したもの、`n = (δa − F)/2π`(整数)。
- **monopole**:`δn = −δF/2π`。立方体の 6 面の F の和は 2π の整数倍で、DeGrand–Toussaint の monopole 数である(`δn` はその符号を変えたもの)。
  `VillainMonopoles` が `δn ≠ 0` の 3-cell を返す。粗い配位には monopole があり、3 次元では電荷の和は 0。
- **admissibility**:すべての plaquette で `|F| < π/3` なら(`VillainAdmissibleQ`)、6 面の和は絶対値が 2π 未満の 2π の整数倍なので 0、つまり `δn = 0` である。
  admissible な配位は平坦な Villain 場で、この節のこれまでの構成(降下、Chern–Simons、Wilson loop)がそのまま使える。Lagrange 乗数 φ は要らない。
- **ゲージ変換**:link のゲージ変換 `θ → θ + δλ` は、Villain 場のゲージ変換 λ と、取り直しで出る整数 m による大きいゲージ変換になる:
  `a′ = a + δλ + 2πm`、`n′ = n + δm`、`F′ = F`。大きいゲージ変換は、コンパクトな変数を実数に持ち上げるときの任意性そのものである。
  したがって、両方の変換で不変な量が link 配位の関数になる。
- **一様な flux**(`UniformFluxLinks[z, dims]`):すべての (μ, ν) 面で plaquette の角度が `2π z_μν/(L_μ L_ν)` の配位。第 1 Chern 数は z で、
  `F = δa − 2πn` の符号から `THooftFlux[n] = −z` になる。降下した Čech cocycle の Chern 数も同じである。
- **4 次元の位相電荷**:admissible な配位では `Q = (1/8π²) Σ F∪F` は整数で、`(1/2) Σ n∪n` に等しく、トーラスの上では Chern 数の Pfaffian
  `z₁₂z₃₄ − z₁₃z₂₄ + z₁₄z₂₃` になる。admissible な範囲の揺らぎとゲージ変換で変わらない。密度 `F∪F` は 2 つの F を x と x + μ̂ + ν̂ に置く形で、
  Lüscher の U(1) の位相電荷密度(hep-lat/9811032)と同じ形である(全体の符号と規格化の規約は照合していない)。
- **3 次元の Chern–Simons の位相**(`VillainChernSimonsPhase[k, dims, h][A]`):平坦な場について、重み `exp(iS_k)·z(n)^k` の位相を 1 を法として返す。
  z は境界条件 h の Grassmann 積分の符号(`GuWenGrassmannSign[dims, h]`)で、奇数 level でだけ効く。link のゲージ変換で不変である
  (符号がないと、奇数 level で 1/2 だけ変わる。テストの例では符号が −1 から 1 に変わる)。`θ → θ + (2π/k) w`(w は閉じた整数 1-cochain)でも
  不変である(Z_k の 1-form 対称性)。monopole があると値はない。

角度が π の有理数倍なら計算は厳密で、浮動小数でも計算できる(取り直しの境界 ±π と admissibility の境界 π/3 の近くでは丸めに注意)。
確かめたのは 3 次元と 4 次元のトーラスである(参照実装で 3×3×3、3×4×5、3⁴、3×4×3×4)。ここで作ったのは配位から不変量を読む側だけで、
配位を生成する側(Wilson や Villain の作用での Monte Carlo)はまだである。

**配列の上で**(`reference/array_reference.py` で確認):θ を `ArrayCochain`(3.8 節。`CochainArray[θ, dims]` で作るか、link の角度の配列から直接組み立てる)で与えると、
`VillainFromLinks` は a と n を配列の上で計算して `ArrayCochain` で返す。`VillainAdmissibleQ`、`VillainMonopoles`、位相電荷の和、
`VillainChernSimonsPhase` の作用の和も配列の上で計算する。

- 値は cell ごとの計算と一致する(3×3×3 の上の配位で、場の値、monopole の一覧、位相)。
- 6⁴ の格子の admissible な配位で、位相電荷が Chern 数の Pfaffian(−2)になる。6³ の格子で、Chern–Simons の位相が link のゲージ変換で不変である
  (符号は −1 から 1 に変わる)。どちらも厳密な数での計算である。
- 機械精度の数の配列でも同じ関数が使える。`Scripts/Benchmark.wls` での計測(2026-11-30、Wolfram Language 15.0.1、ARM の Mac。4 次元で、
  場を作る・admissibility・monopole・位相電荷の合計):辺の長さ 4 で 0.007 秒、8 で 0.08 秒、12 で 0.37 秒、16(65536 site)で 1.1 秒。
  site の数にほぼ比例する。位相電荷は機械精度の数でも −2 になる(ずれは丸めの範囲)。辺の長さ 4 の厳密な数では、配列で 0.023 秒、cell ごとで 0.18 秒。
- 奇数 level の符号(`GuWenGrassmannSign`)と `THooftFlux` は、`ArrayCochain` を受け取るが、cell ごとの評価のままである。

**link 配位の観測量**(`LinkPathAngle`、`WilsonLoopAngles`、`WilsonLoopAverage`、`PolyakovLoopAngles`。`reference/observables_reference.py` で確認)

- `LinkPathAngle[θ, x, 歩の列]`:site x から出る道に沿った角度の和。歩 μ は link (y; μ) の角度を足して y + μ̂ へ進み、歩 −μ は link (y − μ̂; μ) の角度を引いて戻る。
  閉じた道では `exp(i × 和)` が Wilson loop で、和そのものが link のゲージ変換で変わらない。一般の cochain では記号的な式になり、
  plaquette の周りでは `δθ` の値、1×2 の長方形の周りでは 2 つの plaquette の値の和である。
- `WilsonLoopAngles[θ, {μ, r}, {ν, t}, dims]`:r×t の長方形(μ 方向に r 歩、ν 方向に t 歩、戻る)の loop の角度を、すべての基点について配列で返す。
  link の配列を回して足すだけで、辺が格子の長さ以上でもよい。1×1 は plaquette の角度(μ < ν なら `δθ` の値)。
- **Stokes**:`A = VillainFromLinks[θ]` について、loop の角度と、長方形の上の曲率 F の和の差は 2π の整数倍である
  (長方形の中の n の和と、link の取り直しの整数)。Wilson loop は `exp(i Σ F)` で、整数の場 n は現れない。
- `WilsonLoopAverage[θ, r, t, dims]`:すべての基点、すべての面、2 通りの形(r×t と t×r)についての cos の平均。1 つの配位の Wilson loop の実部である。
  `r = t = 1` は plaquette の平均で、Wilson 作用は `β × (plaquette の数) × (1 − 平均)` になる。
- `PolyakovLoopAngles[θ, μ, dims]`:方向 μ に格子を一周する直線に沿った和。隣り合う 2 本の差は、その間の plaquette の角度の和である。
- **1-form 対称性**:方向 ν に 1 回巻く閉じた整数 1-cochain w について `θ → θ + (2π/k) w` とすると、方向 ν の Polyakov loop の角度に 2π/k が足され、
  ほかの方向の Polyakov loop と長方形の loop は変わらない。Chern–Simons の位相を変えない変換(上の Z_k)が、巻きついた線には位相として働く。
- **一様な flux**:(μ, ν) 面の r×t の loop は `exp(2πi r t z_μν/(L_μ L_ν))`。方向 ν の Polyakov loop は、μ 方向に 1 つ進むごとに `2π z_μν/L_μ` だけ回る。
  4×4×4 で z₁₂ = 1、z₁₃ = −1、z₂₃ = 0 のとき、cos の平均は 2×2 で 1/3、2×4 で −1/3、4×4 で 1。

確かめたのは、3×4、3×4×5、2×3×2×3 のトーラスの上の乱数の配位(道に沿った和との一致、ゲージ不変性、Stokes、Polyakov loop の差と 1-form 対称性)と、
一様な flux(4³、3×4×5、3⁴)である。ここにあるのは 1 つの配位の上の値で、配位の集まりの上の平均(期待値、Creutz 比、誤差)は利用者の側で取る。
相関関数(Polyakov loop の 2 点関数など)と、双対格子の上の 't Hooft loop はまだない。

**Villain の重みと、Z_N の模型の厳密な双対性**(`VillainWeight`、`VillainCharacter`、`ZNVillainWeights`、`ZNDualWeights`、`ZNPartitionFunction`、
`ZNClosedCochainSum`、`ZNDualityQ`。`reference/duality_reference.py` で確認)

ここまでの Villain 場は、与えられた配位か、平坦な場(`δn = 0`)だった。力学(重みを掛けて配位について和を取ること)への最初の一歩として、
和が有限で、厳密に計算できる場合を作る。

- **Villain の重み**:整数の場 n を cell ごとに自由に足し上げた(monopole を許した)とき、1 つの cell の重みは角度 x の周期関数

  `w_β(x) = Σ_n exp(−(β/2)(x − 2πn)²) = Σ_m c_m e^(imx)`、`c_m = exp(−m²/2β)/√(2πβ)`

  である(`VillainWeight[β][x]`、`VillainCharacter[β][m]`。2 つ目の等号は Poisson の和公式)。元の Villain 模型は、link 変数だけの理論で、
  plaquette の作用が `−log w_β(F)` のものである。
- **Z_N の模型**(`ZNPartitionFunction[w, p, dims]`):Z_N に値を持つ p-cochain a について、(p+1)-cell ごとの重み `w((δa)(c))` の積を足し上げる
  (p = 0 が clock 模型、p = 1 がゲージ理論)。重みは記号でよく、結果は重みの多項式になる。`δa` の値の全体(coboundary のなす部分群)を並べて計算する。
  4 つ目の引数で背景場 B(ひねった境界条件)を `δa + B` として入れられる。
- **双対性は、cochain 複体の上の Poisson の和公式である**(`ZNDualityQ[N, p, dims]`):偶の重み(`w(x) = w(−x)`)について、重みの多項式として

  `Z_p[w] = N^(N_p − N_(p+1)) Σ_{閉じた (d−p−1)-cochain f} Π_c ŵ(f(c))`、`ŵ(m) = Σ_x w(x) e^(−2πi m x/N)`

  が成り立つ(N_k は k-cell の数、ŵ は `ZNDualWeights`、右辺の和は `ZNClosedCochainSum`)。重みを Fourier 展開して a について足すと、
  展開の添字 m(Z_N 係数の (p+1)-chain)に `∂m = 0` が課される。周期的な立方格子では、閉じた chain は閉じた (d−p−1)-cochain と同じものである
  (Poincaré 双対。偶の重みでは向きの符号は効かない)。
- **右辺は、ひねった境界条件について足した双対の模型である**:閉じた q-cochain は「coboundary + トーラスの類の代表」なので、

  `Σ_{閉じた f} Π ŵ(f(c)) = (1/|Z^(q−1)|) Σ_h Z_(q−1)[ŵ; h]`

  (h は `N^binom(d, q)` 個の類の代表で、壁 `x_μ = 0` の積。`|Z^(q−1)|` は閉じた (q−1)-cochain の数)。1 つの sector だけでは等しくならない。
- 例:1 次元は転送行列(`Z = Σ_m ŵ(m)^L`)。2 次元のゲージ理論は `N^(N₁−N₂) Σ_m ŵ(m)^V`。d = 2、p = 0 はトーラスの上の Kramers–Wannier の双対性
  (Ising 模型では 4 つの sector)。d = 3 では Z₂ ゲージ理論と Ising 模型(Wegner)。2×2 のトーラスの Ising 模型は `2w₀⁸ + 12w₀⁴w₁⁴ + 2w₁⁸`。
- **Z_N の Villain 模型は、自分と同じ形に移る**:`w_β` を U(1) の部分群 Z_N に制限すると(`ZNVillainWeights[β, N]`)、その Fourier 変換は、
  `β′ = N²/(4π²β)` での Villain の重みの `N/√(2πβ)` 倍である。N → ∞ では、双対の変数は整数になる(係数 `c_m`、m ∈ Z)。

確かめたこと:参照実装で、配位の全数え上げとの一致(小さい格子)、乱数で選んだ偶の重みでの双対性(1〜3 次元の 18 通り。Z₂、Z₃、Z₄、Z₆)、
sector への分解、Villain の重みの変換(数値。誤差は 10⁻¹⁵ 程度)。Wolfram Language のテストでは、一般の偶の重み(記号)についての多項式の等式として確かめる
(その格子と N については、すべての偶の重みに対する証明になる)。

成り立つ範囲と、まだないもの:周期的な立方格子と偶の重みに限る。部分群を並べるので小さい格子に限られる(2×2×2 の Z₂ で、閉じた 2-cochain が 131072 個)。
4 次元のゲージ理論の自己双対性は数え上げていない。U(1) そのものの双対性(modified Villain の Lagrange 乗数を含む形、整数の双対変数、monopole の気体)は
下の「分配関数、厳密な双対性、monopole の sector」にある。観測量を含む双対性(Wilson loop と 't Hooft loop)はまだない。

**自由場としての modified Villain:期待値の厳密な式**(`VillainSelfEnergy`、`VillainFluxFactor`、`VillainExpectation`、`RectangleSurface`、
`VillainWilsonLoopExpectation`。`reference/expectation_reference.py` で確認)

monopole のない Villain 理論(重み `exp(−(β/2)|F|²)`、`F = δa − 2πn`、`δn = 0`)は自由場で、トーラスの上で厳密に解ける。次数 p は任意である。

- **分解**:閉じた整数の n は「coboundary + トーラスの類の代表」である。coboundary の部分は a に吸収でき(a は実数全体を動く)、類 z は調和な代表 h_z
  (方向の組 S の cell の上で定数 `z_S/L_S`。L_S は S の辺の長さの積)で表せる。したがって `F = δa′ − 2π h_z` で、2 つの部分は直交し、
  `|F|² = |δa′|² + 4π² V Σ_S z_S²/L_S²`(V は site の数)。
- **期待値**(`VillainExpectation[β, s, dims]`):任意の実の (p+1)-cochain s について

  `⟨exp(i⟨s, F⟩)⟩ = exp(−G(s)/2β) × Π_S ϑ_S`

  - `G(s) = |P_exact s|² = ⟨δ†s, (δ†δ)⁺ δ†s⟩`(`VillainSelfEnergy[s, dims]`):s の完全な部分の長さの 2 乗。整数の s では有理数で、厳密に出る。
    p = 1 で s が面の指示関数なら、その境界を流れるカレントの格子 Coulomb エネルギーである。
  - `ϑ_S = Σ_z exp(−2π²βV z²/L_S²) cos(2πz σ_S/L_S) / Σ_z exp(−2π²βV z²/L_S²)`(`VillainFluxFactor`):flux の sector の和。
    σ_S は、方向の組が S の cell の上の s の和。θ 関数で書く。
- **Wilson loop**(`VillainWilsonLoopExpectation[β, q, {μ, r}, {ν, t}, dims]`):s を「長方形の plaquette の上で q」(`RectangleSurface` の q 倍)に取ると、
  `exp(i⟨s, F⟩)` は電荷 q の Wilson loop である(上の Stokes。n は整数なので現れない)。
- **計算の仕方**:周期的な立方格子の Hodge Laplacian は、cochain の成分ごとにスカラーの Laplacian として働く。したがって `δ†s` の各成分にスカラーの
  Green 関数を掛ければよい。site を 1 つ固定した V−1 次の厳密な線形方程式を解く(各成分の和は 0 なので、固定の仕方に依らない)。
- **値**:辺の長さが等しい格子の plaquette は `G = 2(V − 1)/(dV)`(4³ で 21/32、3⁴ で 40/81)。弱結合での plaquette の平均 `exp(−1/(dβ))` の、有限体積での形である。
  最高次数では `G = Σs² − (Σs)²/V` で、2 次元の長方形は `A(1 − A/V)`(面積則)。`G(δb) = |δb|²`、調和な s と余完全な s では 0。
  4³ で β = 1 のとき、1×1 の loop は 0.7195、2×2 は 0.3861(flux の sector の因子は 0.9989 と 0.9858)。
- **2 次元では指標展開と一致する**:`⟨W⟩ = Σ_m c_m^(V−A) c_(m+q)^A / Σ_m c_m^V`(`c_m` は上の `VillainCharacter`)。平方完成と Poisson の和公式で、
  上の「Gauss の部分 × θ 関数の比」になる。数値で 10⁻¹⁵ まで一致する。2 次元では 3-cell がないので、monopole のある元の Villain 模型でも同じ値である。

確かめたこと:参照実装で、G をスカラーの Green 関数で計算したものが、完全な cochain への射影(線形代数)と一致すること(次数 1〜3、辺の長さ 2 を含む 9 通りの格子)、
上の性質、類の代表と調和な代表の差が完全であること、2 次元での指標展開との一致(3 通りの格子、3 通りの β、電荷 1〜3)。

成り立つ範囲と、まだないもの:monopole のない理論に限る。3 次元以上の元の Villain 模型では、この値に monopole の気体の寄与が掛かる
(分配関数についての分解は次の項に、観測量についてはその次の項にある)。
3 次元では、monopole の sector についての和の 1 項として、整数の双対模型(指標展開)と突き合わせて確かめた(2 つ下の項。2×2×2 と 2×2×3)。
4 次元以上では、式の部品(G、分解の直交性)は確かめたが、期待値そのものを独立な計算と比べてはいない。
't Hooft 演算子は下の項にある。厳密な線形方程式なので、site の数は数百までを想定している(大きい格子では、下の `Method -> "Fourier"` を使う)。

**分配関数、厳密な双対性、monopole の sector**(`TorusSpanningTreeCount`、`CoboundaryLatticeDeterminant`、`VillainPartitionFunction`、`VillainDualCoupling`、
`VillainDualityFactor`、`VillainMonopoleEnergy`、`VillainSectorWeight`。`reference/monopole_reference.py` で確認)

期待値では打ち消し合っていた規格化を含めて、分配関数そのものを閉じた式で出す。これで、U(1) の双対性と、monopole のある元の Villain 模型の分解が、
等式として確かめられる。次数 p と次元 d は任意である。

- **整数の cochain の格子**:トーラスのコホモロジーには torsion がないので、整数の k-coboundary の全体 `δC^(k−1)(Z)` は `C^k(Z)` の原始的な部分格子である。
  その行列式(余体積の 2 乗)は

  `D_k = τ^binom(d−2, k−1) V^binom(d−2, k−2)`(d ≥ 2)

  である(`CoboundaryLatticeDeterminant[k, dims]`)。τ は格子をグラフと見たときの全域木の数(`TorusSpanningTreeCount[dims]`。行列木定理)、V は site の数。
  k = 1 は「グラフの整数の cut の格子の行列式は全域木の数である」という古典的な事実で、k = d は和が 0 の整数の格子(行列式 V)である。
  整数の k-cycle の格子も同じ行列式を持つ。漸化式 `D_0 = 1`、`D_(k+1) D_k = τ^binom(d−1, k) V^binom(d−1, k−1)` から計算する。
  この漸化式は、`det′(δ†δ) = (Vτ)^binom(d−1, k)`(Hodge Laplacian が成分ごとにスカラーの Laplacian であること)と、
  `det′(δ†δ) = (閉じた整数 k-cochain の格子の行列式) × D_(k+1)` から出る。
  例:3×4 で τ = 367500、(D_0, D_1, D_2) = (1, 367500, 12)。2×2×2 で τ = 49152、D_2 = τV = 393216。
- **modified Villain の分配関数**(`VillainPartitionFunction[β, p, dims]`):p-cell の角度 a を [0, 2π) で積分し、閉じた整数の n について足すと

  `Z_p(β) = (2π)^(N_p − r_p) (2π/β)^(r_p/2) D_(p+1)^(−1/2) Π_{|S| = p+1} θ₃(0, exp(−2π²βV/L_S²))`

  (N_p は p-cell の数、`r_p = binom(d−1, p)(V − 1)` は δ の階数)。n の coboundary の部分についての和が a を実数全体に広げる。
  a の余完全な部分の Gauss 積分が `(2π/β)^(r_p/2) det′(δ†δ)^(−1/2)`、閉じた方向の体積が `(2π)^(N_p − r_p) ×`(閉じた整数 p-cochain の格子の余体積)、
  類についての和が θ 関数を与え、行列式と余体積は `D_(p+1)^(−1/2)` にまとまる。
  p = −1 は「場 a がなく、定数の整数 n について足す」もの(θ 関数 1 つ)で、双対性の端に現れる。
- **双対性**(`VillainDualCoupling[β] = 1/(4π²β)`、`VillainDualityFactor`):

  `Z_p(β) = (2π)^(N_p − N_(p+2)) (2πβ)^(−N_(p+1)/2) Z_(d−p−2)(1/(4π²β))`

  n についての Poisson の和公式で出る。`δn = 0` を課す Lagrange 乗数(次数 p+2 の角度)が、双対格子の上の (d−p−2)-cochain の場になる。
  2 次元の XY 模型(p = 0)と 4 次元のゲージ理論(p = 1)は自己双対で、β と `1/(4π²β)` が入れ替わる。3 次元ではゲージ理論(p = 1)と XY 模型(p = 0)が移り合う。
  p = d − 1 の相手は p = −1 で、これは指標展開 `(2π)^(N_p) Σ_m c_m^V` と同じ式である。
  閉じた式の上では、θ 関数の Jacobi の変換と、上の D_k の関係に帰着する。
- **元の Villain 模型は、modified Villain と monopole の気体の積である**:n を自由に足すと(monopole `M = δn` を許すと)

  `Z^V_p(β) = Z_p(β) × Σ_M W(M)`、`W = exp(−2π²β E) × Π_S ϑ_S(σ_S)/ϑ_S(0)`

  - `E(n) = |P_coexact n|² = ⟨δn, Δ⁺ δn⟩`(`VillainMonopoleEnergy[n, dims]`):monopole の格子 Coulomb エネルギー。整数の n では有理数で、厳密に出る。
    上の `VillainSelfEnergy`(完全な部分)、調和な部分 `Σ_S (S の cell の上の n の和)²/V` と合わせると、`Σ n²` になる。
  - `ϑ_S(σ) = Σ_z exp(−2π²βV (z + σ)²/L_S²)`、`σ_S = (S の cell の上の n の和) × L_S/V`:monopole があると、平行な面を貫く flux が面ごとに違い、
    その平均が整数からずれる。そのずれが σ_S である。
  - `VillainSectorWeight[β, n, dims]` が W である。monopole の配位を、それを作る整数の場 n で指定する。W は `δn` だけで決まる
    (n に閉じた整数の cochain を足しても変わらない)。
  - 例:3 次元のゲージ理論で n が plaquette 1 つなら、M はその plaquette を共有する 2 つの立方体の monopole と反 monopole である。
    2 次元の XY 模型で n が link 1 つなら渦と反渦、4 次元のゲージ理論で n が plaquette 1 つなら、それを囲む monopole の loop である。
    2×3×4、β = 0.5 で、plaquette 1 つの sector の重みは、面の向きによって 0.021、0.031、0.069。
- **整数の双対模型**:指標展開では `Z^V_p(β) = (2π)^(N_p) (2πβ)^(−N_(p+1)/2) Σ_m exp(−|m|²/2β)` で、和は整数の (p+1)-cycle m についてである。
  双対格子の上では、閉じた整数の (d−p−1)-cochain についての和になる(2 次元の XY 模型と 3 次元のゲージ理論では、整数の高さの模型に、ひねった境界条件の和を付けたもの)。
  この和を取る関数は Wolfram Language の側にはない(参照実装で数え上げている)。

確かめたこと:参照実装で、(i) τ が Laplacian の固有値の積と合うこと、`det′(δ†δ) = (Vτ)^binom(d−1, k)`、整数の coboundary の格子と cycle の格子の行列式
(整数の行基本変形で基底を作る)が上の式に一致すること(1〜4 次元の 14 通りの格子のすべての次数)、(ii) 完全・調和・余完全の 3 つの部分の和が `Σ n²` になること、
(iii) 双対性(対数の差が 10⁻¹³ 以下。12 通りの格子、4 通りの β、p = −1 から d − 1)と、p = d − 1 での指標展開との一致、
(iv) 「modified Villain × monopole の気体」と整数の双対模型の一致。(iv) は、整数の cycle と monopole の配位をそれぞれ数え上げて比べる(exp(−30) より小さい項を落とす)。
2 次元の XY 模型(2×2、2×3、3×3)と 3 次元のゲージ理論(2×2×2、2×2×3)で、対数の差が 10⁻⁸ 以下である。辺の長さ 1 を含む格子
(2×2×1 と、monopole が loop になる 2×2×1×1 のゲージ理論)でも一致する。2×2×2 の XY 模型(渦の loop)は、数え上げる格子の階数が大きく、
打ち切りのために 10⁻⁴ までしか確かめられていない(打ち切りを上げると差は減る)。
Wolfram Language のテストでは、双対性を厳密な β と 30 桁の数値で、格子の行列式を Hermite 標準形から独立に確かめ、
2×1 と 3×1 の格子では monopole についての和を閉じた式(θ 関数、指標展開)と比べる。

成り立つ範囲と、まだないもの:周期的な立方格子に限る。τ は V−1 次の整数の行列式、E は V−1 次の厳密な線形方程式なので、site の数は数百までを想定している。
monopole についての無限和を取る関数はない。重みは個々の配位について出るので、和の範囲は利用者が決める。
観測量への monopole の寄与は次の項に、't Hooft 演算子はその後の項にある。

**monopole の sector の上の期待値:元の Villain 模型の Wilson loop**(`VillainMonopoleFlux`、`VillainSectorExpectation`、`VillainMonopoleGasExpectation`、
`VillainMonopolePairs`、`VillainMonopoleField`。`reference/gas_reference.py` で確認)

元の Villain 模型(n を自由に足す)の `exp(i⟨s, F⟩)` の期待値を、monopole の sector についての和として書く。s は実の (p+1)-cochain で、
p = 1 で s が面なら Wilson loop、p = 0 で s が link の道なら XY 模型の 2 点関数である。

- **sector ごとの期待値**(`VillainSectorExpectation[β, s, n, dims]`):n の sector(`δn` が同じ整数の場の全体)では
  `F = δa′ − 2π(n の余完全な部分) − 2π(調和な部分)` で、

  `⟨exp(i⟨s, F⟩)⟩_n = exp(−G(s)/2β) × exp(−2πi Φ(s, n)) × Π_S ϑ_S(σ_S, −x_S)/ϑ_S(σ_S, 0)`

  - `G(s)` は上の `VillainSelfEnergy` で、すべての sector に共通である。
  - `Φ(s, n) = ⟨s, P_coexact n⟩ = ⟨δs, Δ⁺ δn⟩`(`VillainMonopoleFlux[s, n, dims]`):monopole `δn` の Coulomb 場が s を貫く flux(−2π を単位として)。
    整数の cochain では有理数で、厳密に出る。対称で、`Φ(n, n)` は `VillainMonopoleEnergy` である。
  - `ϑ_S(σ, x) = Σ_z exp(−2π²βV (z + σ)²/L_S² + 2πi (z + σ) x)`、`σ_S` は上の sector のずれ、`x_S = (S の cell の上の s の和)/L_S`。
  - n と −n の sector は複素共役の値を与える。monopole のない sector では `VillainExpectation` になる。
- **sector についての平均**(`VillainMonopoleGasExpectation[β, s, {n₁, n₂, …}, dims]`):重み W(上の `VillainSectorWeight`)での平均を、
  monopole のない sector、与えた sector、その符号を変えた sector に限って取る。すべての sector を入れれば厳密な値になる。
  有限個で打ち切った値は近似で、その誤差は見積もっていない。
- **sector を作る**:`VillainMonopolePairs[p, dims]` は最小の sector(1 つの (p+1)-cell の上で 1)を、`δn` が符号を除いて重ならないように並べる
  (3 次元のゲージ理論では plaquette を共有する 2 つの立方体の monopole と反 monopole、2 次元の XY 模型では link をはさむ渦と反渦、
  4 次元のゲージ理論では plaquette を囲む monopole の loop)。`VillainMonopoleField[<|x₁ -> q₁, …|>, dims]` は、最高次数の cell(3 次元なら立方体)ごとの
  電荷を与えて、`δn` がその電荷になる整数の (d−1)-cochain を作る(原点からの紐の和。電荷の和は 0)。
- **整数の双対模型**(厳密な値。参照実装):`⟨exp(i⟨s, F⟩)⟩ = Σ_m exp(−|m − s|²/2β) / Σ_m exp(−|m|²/2β)`、和は整数の (p+1)-cycle m について。
- 値:2×2×2、β = 0.9 の plaquette で、monopole なし 0.7230、最近接の対まで 0.7176、厳密な値 0.7149。
  3×4 の XY 模型、β = 0.6 で、隣り合う site の 2 点関数は、渦なし 0.6941、最近接の渦の対まで 0.6813。

確かめたこと:参照実装で、(i) `Φ` を Green 関数で計算したものが射影(`⟨s, n⟩` から完全な部分と調和な部分を引いたもの)と一致すること、
(ii) すべての sector を数え上げた和(exp(−30) より小さい項を落とす)が、整数の双対模型と一致すること。2 次元の XY 模型(2×3、3×3。link 1 つと 2 つ)、
3 次元のゲージ理論(2×2×2 で差は 10⁻⁸ 以下。plaquette、plaquette 2 つ、係数 1/2、電荷 2。2×2×3 では打ち切りを下げていて 10⁻⁷ 以下)、
辺の長さ 1 を含む格子。3×1 の格子では閉じた式 `θ₂(0, q)/θ₃(0, q)`(`q = exp(−1/2β)`)になる。
(ii) は、monopole のない sector の項と、すべての sector に共通な因子 `exp(−G/2β)` を含む式全体の確認なので、上の自由場の式を 3 次元で確かめたことにもなる。
Wolfram Language のテストでは、参照実装の値との一致と、3×1 の格子でのすべての sector の和(厳密な β、30 桁)を確かめる。

成り立つ範囲と、まだないもの:周期的な立方格子に限る。Laplacian の厳密な逆行列を格子ごとに 1 度作って使うので、site の数は数百までを想定している。
最近接の対だけで打ち切ると、確かめられる小さい格子では monopole の補正の 3 分の 2 ほどしか出ない(2×2×2 の plaquette、β = 0.7〜1.1)。
残りは主に、対が 2 つ並んでトーラスを貫く flux のずれが整数になる配位で、小さいトーラスに固有のものである。
重みの大きい sector を順に尽くす関数はなく、sector の選び方は利用者の側にある。大きな体積では、離れた monopole が効くことが知られているが
(3 次元の閉じ込め)、ここでは確かめていない。4 次元以上での独立な確認はまだない('t Hooft 演算子は下の項にある)。

**大きい格子のための数値版:`Method -> "Fourier"`**(`VillainLogPartitionFunction`。`reference/fourier_reference.py` で確認)

ここまでの関数は Laplacian の厳密な線形方程式を解くので、site の数は数百までだった。次の関数は、最後の引数に `Method -> "Fourier"` を付けると、
機械精度の数で、Fourier 変換を使って計算する:`VillainSelfEnergy`、`VillainMonopoleEnergy`、`VillainMonopoleFlux`、`VillainExpectation`、
`VillainWilsonLoopExpectation`、`VillainSectorWeight`、`VillainSectorExpectation`、`VillainMonopoleGasExpectation`。
付けなければ(または `Method -> "Exact"` では)、これまでどおり厳密に計算する。

- **仕組み**:Hodge Laplacian は cochain の成分ごとにスカラーの Laplacian で、運動量 k での固有値は `Σ_μ (2 − 2cos(2πk_μ/L_μ))` である。
  したがって `⟨δu, Δ⁺ δv⟩` は、Parseval の等式で「成分と k ≠ 0 についての `conj(Û) V̂ / 固有値` の和」になる。cochain は配列の上で評価する(3.8 節の `CochainArray`)。
- 余完全な部分 E と flux Φ は、この形そのものである。完全な部分は `G(s) = Σs² − (調和な部分) − E(s)` で出す(δ の配列だけで済む)。
- sector の重みは対数で作る(小さい因子の積が、機械精度の数の下限を割らないように)。flux の sector の和は、上の 2 つの項と同じ直接の和である。
- `VillainLogPartitionFunction[β, p, dims]` は分配関数の対数で、全域木の数を、固有値の対数の和から取る。16³、β = 1 のゲージ理論で 11629.99。
- 値:16³、β = 1 の Wilson loop(monopole なし)は、1×1 で 0.7165、2×2 で 0.3533、4×4 で 0.0543、4×8 で 0.0073。
  4×4 の loop を貫く、plaquette 1 つの sector(隣り合う立方体の monopole と反 monopole)の flux は、loop のすぐ上で −0.160、離れたところで −0.0013。
  8⁴ の plaquette は `G = E = 4095/8192`(完全な部分と余完全な部分が等しい)。32×32 の XY 模型、β = 1.2 で、8 link 離れた 2 点関数は 0.6209(渦なし)。

確かめたこと:参照実装(素朴な離散 Fourier 変換)で、小さい格子の厳密な有理数との一致(E、Φ、G、重み、期待値、分配関数の対数。差は 10⁻¹³ 以下)と、
辺の長さが等しい格子の plaquette が `2(V − 1)/(dV)` になること(16³ と 8⁴)。Wolfram Language のテストでは、小さい格子で厳密な方法との一致を、
16³、8⁴、32×32 で参照実装の値との一致を確かめる。

成り立つ範囲と、まだないもの:既定は厳密な方法のままなので、大きい格子では `Method -> "Fourier"` を自分で付ける必要がある。
sector を 1 つ評価するごとに cochain を配列に直すので、sector の数が数千になると遅い(並進で移り合う sector は、次の項の方法でまとめて足す)。
実行時間(2026-12-01、Wolfram Language 15.0.1、ARM の Mac):テストの 16³ の部分(Wilson loop 5 つ、エネルギー、flux、sector、分配関数の対数など約 20 個の評価)が 0.44 秒、
8⁴ の部分(6 個の評価)が 0.26 秒。`G(s)` は差で出すので、面積の大きい s では桁が少し落ちる(面積 A に対して 10⁻¹⁶ × A 程度)。
結果は機械精度の数で、厳密な有理数は出ない。

**並進で移り合う sector の和:`Method -> "Translations"`**(`VillainMonopoleShapes`。`reference/translations_reference.py` で確認)

`VillainMonopoleGasExpectation[β, s, {n₁, …}, dims, Method -> "Translations"]` は、monopole のない sector と、与えた sector のすべての並進、
その符号を変えたものについて和を取る。異なる sector は、それぞれ 1 回だけ数える。機械精度の数で、Fourier 変換を使う。

- 重み W と flux の sector の比は、並進で変わらない。flux は相関 `Φ(s, n_a) = Σ_y U(y + a) M(y)`(`U = Δ⁺ δs`、`M = δn`)で、
  すべての並進 a について、1 回の Fourier 変換で出る。
- **並進が同じ sector を与えることがある**:`A(a) = Σ_y M(y + a) M(y)` として、`A(a) = A(0)` となる a は M を変えない並進で、その数で割る。
  `A(a) = −A(0)` となる a があれば、−M は M の並進なので、符号を変えたものを重ねて数えない(辺の長さ 2 の方向をはさむ最近接の対がこの場合である)。
- 与えた sector どうしが並進と符号で移り合うときは、後のものを落とす。`δn = 0` のものも落とす。
- `VillainMonopoleShapes[p, dims]` は、原点の (p+1)-cell の上で 1 の cochain を、方向の組ごとに 1 つ並べる。これを渡すと、
  すべての最近接の対(`VillainMonopolePairs`)についての和になる。
- 値:16³ の 4×4 の loop で、β = 0.7 のとき、monopole なしが 0.015552、最近接の対すべて(24576 個の sector)を入れて 0.015438。β = 1 では 0.054251 と 0.053860。
  8⁴ の plaquette、β = 0.9 で、0.757516 と 0.757334(plaquette を囲む monopole の loop、49152 個)。
  32×32 の XY 模型、β = 0.9 の、8 link 離れた 2 点関数で、0.529659 と 0.527749(渦の対、4096 個)。

確かめたこと:参照実装で、異なる sector をすべて並べた和との一致(差は 10⁻¹⁵ 程度。XY 模型の link、辺の長さ 2 を含む 3 次元の plaquette、
plaquette の列(sector を変えない並進がある)、重ねて与えた sector、2 種類の sector、monopole の loop)と、
`VillainMonopoleShapes` での和が `VillainMonopolePairs` での和に等しいこと。Wolfram Language のテストでは、小さい格子で厳密な方法の和との一致を、
16³、8⁴、32×32 で参照実装の値との一致を確かめる。

成り立つ範囲と、まだないもの:これは、選んだ種類の sector についての和を速く取る仕組みで、打ち切りの誤差は見積もっていない。
**上の 16³ と 8⁴ の値は「選んだ sector についての和」であって、元の Villain 模型の近似ではない**:その結合では、足した sector の重みの和が 1 よりずっと大きい
(16³ の最近接の対で、β = 0.7 のとき 246、β = 1 のとき 34)。monopole が希薄でないので、対を 1 つまでしか入れない和には意味がない。次の項を参照。

**すべての対の和と、希薄さの目安**(`VillainMonopolePairExpectation`。`reference/pairs_reference.py` で確認)

最高次数の monopole(2 次元の XY 模型の渦、3 次元のゲージ理論の monopole。p = d − 2)について、monopole と反 monopole の対を、
すべての位置とすべての間隔について足す。`VillainMonopolePairExpectation[β, s, dims]` が、次の 5 つを返す。

- 間隔 r の対(x に −1、x + r に +1)では、エネルギーは `2(g(0) − g(r))`(g は Laplacian の Green 関数)、flux の sector のずれは r だけで決まり、
  flux は `U(x + r) − U(x)`(`U = Δ⁺ δs`)である。したがって位置 x についての和は、場 `exp(−2πi U)` の自己相関になり、
  すべての間隔についての和が、site の数に比例する手間で出る。
- `"PairWeight"`:対の重みの総和 `P = V Σ_(r≠0) W(r)`。**これが希薄さの目安である**。P が小さくなければ、対 1 つまでの和には意味がない。
- `"Free"`(monopole なし)、`"Ratio"`(monopole なしと対 1 つの sector での平均)、`"FirstOrder"`(重みの 1 次まで)、
  `"Exponentiated"`(対が独立だとして指数の肩に上げたもの)。P が小さければ 3 つの見積もりはほぼ一致し、その差が 2 次の大きさの目安になる。
- **確かめられる格子での誤差**(すべての monopole の配位についての和と比べる):

  | 格子 | β | P | monopole なし | 最近接の対 | すべての対 |
  |---|---|---|---|---|---|
  | 3×3×3、plaquette | 1.8 | 5×10⁻⁴ | 3×10⁻⁵ | 3×10⁻⁶ | 2×10⁻⁷ |
  | 3×3×3、plaquette | 1.4 | 1×10⁻² | 6×10⁻⁴ | 1×10⁻⁴ | 2×10⁻⁵ |
  | 4×4 の XY、2 link | 1.3 | 8×10⁻⁵ | 2×10⁻⁵ | 5×10⁻⁷ | 1×10⁻⁷ |
  | 2×2×3、plaquette | 1.3 | 5×10⁻³ | 5×10⁻⁴ | 8×10⁻⁵ | 6×10⁻⁵ |

  P が小さいところでは、すべての対を足すと誤差が 1〜2 桁下がる。辺の長さ 2 を含む格子では下がり方が小さい(対が 2 つ並んでトーラスを貫く配位が効く)。
- **3 次元では、大きい格子で P が小さくなるのは β がかなり大きいときだけである**:16³ で、P は β = 1 で 1400、β = 1.5 で 14、β = 2 で 0.16、β = 2.5 で 0.003。
  monopole のエネルギーは距離が離れても有限なので、対の数が体積の 2 乗で増えるためである。β = 2.5 の 4×4 の loop は、monopole なしが 0.313579、
  3 つの見積もりがどれも 0.313561。β = 1.5 では 3 つは 0.138、0.062、0.081 と食い違い、どれも信用できない。
- 2 次元の XY 模型では、β が大きいと対の重みが距離の冪で落ちるので、P は小さい:32×32 で β = 1.5 のとき P = 0.0015、8 link 離れた 2 点関数は
  0.682964(渦なし)から 0.682953。β = 0.9 では P = 0.64 で、希薄とは言えない。

確かめたこと:参照実装で、P と和の分子が、すべての対を並べた和と一致すること(差は 10⁻¹⁵ 程度。3×4、2×3 の XY 模型、2×3×4、3×3×3、2×2×2)、
上の表の誤差(厳密な側は、すべての monopole の配位の数え上げ。これは整数の双対模型と一致することを上で確かめてある)。
Wolfram Language のテストでは、2×3×4 で 276 個の対を並べた和との一致と、参照実装の値との一致を確かめる。

成り立つ範囲と、まだないもの:最高次数の monopole(p = d − 2)に限る。4 次元のゲージ理論の monopole は loop なので、この関数は使えない。
P が小さくないところ(3 次元の閉じ込めが起きる結合を含む)では、monopole の気体そのもの(整数の双対模型)を扱う必要があり、
それには配位の生成(Monte Carlo)か、双対模型の別の解き方が要る。どちらもまだない。

**'t Hooft 演算子と、演算子を含む双対性**(`VillainDualCochain`、`VillainTHooftExpectation`。`reference/thooft_reference.py` で確認)

modified Villain 理論(整数の場 n は閉じている)の 't Hooft 演算子は、条件 `δn = 0` を、与えた整数の (p+1)-cochain n₀ の `δn = δn₀` に置き換える操作である。
n₀ が Dirac の面で、`δn₀` が monopole(2 次元の XY 型の模型では渦の対、3 次元のゲージ理論では monopole の対、4 次元では monopole の loop)。
その期待値は、上の sector の重みそのものである。

- `VillainTHooftExpectation[β, n, dims]` は `VillainSectorWeight[β, n, dims]`。Wilson 演算子と一緒にしたものが
  `VillainTHooftExpectation[β, s, n, dims]` で、

  `Q_β(s, n) = W(n) ⟨e^{i⟨s, F⟩}⟩_n = exp(−G(s)/2β − 2π²β E(n) − 2πi Φ(s, n)) Π_S ϑ_S(σ_S(n), −x_S(s)) / ϑ_S(0, 0)`

  である。位相 `e^{−2πiΦ}` は、monopole の Coulomb 場が Wilson 演算子の面を貫く flux。n と −n で複素共役になる。
- **双対 cochain** `VillainDualCochain[c, dims]`:k-cochain c から (d−k)-cochain ⋆c を作る。
  `(⋆c)(x + e_S, S の補集合) = sign(S, 補集合) c(x, S)`(e_S は S の方向の単位ベクトルの和)。
  cup 積の前面と後面の取り方に合わせてあり、`∫ a ∪ ⋆c = Σ a c` になる。⋆ は 2 乗和を保ち、`δ⋆c = (−1)^k ⋆δ†c` なので、
  exact な部分と coexact な部分を入れ替える:`G(⋆n) = E(n)`、`E(⋆s) = G(s)`。2 回かけると `(−1)^(k(d−k))` 倍と、すべての方向への 1 歩の並進。
- **演算子を含む双対性**:`β̃ = 1/(4π²β)` として、次数 k = p + 1(1 ≤ k ≤ d − 1)の実数値の s、n について

  `Q_β(s, n) = e^{−2πi⟨s, n⟩} Q̃_β̃(⋆n, −⋆s)`

  (右辺は (d−p−2)-cochain の理論)。**s と n が整数なら位相は 1** で、Wilson 演算子と 't Hooft 演算子が入れ替わる。
  とくに `⟨T(n)⟩_β = ⟨W(⋆n)⟩_β̃`:'t Hooft 演算子の期待値は、双対な結合での、双対 cochain の Wilson 演算子の期待値である。
- 導出に使うのは 3 つだけである:⋆ が exact と coexact を入れ替えること、flux の sector の θ 関数の Poisson の和公式
  (方向の組 S とその補集合で `t̃ = 1/t`)、`⟨s, P_coexact n⟩ + ⟨s, P_harmonic n⟩ = ⟨s, n⟩ − ⟨s, P_exact n⟩`。
- **成り立つ条件**:整数でない電荷の Wilson 演算子(s が整数でない)は、面に依存する演算子である。このとき両辺は位相 `e^{−2πi⟨s, n⟩}`
  (Wilson 演算子の面と Dirac の面の交わり)だけずれる。2×2×3 で、電荷 1/2 の面が Dirac の面と 1 回交わる例では、両辺の符号が逆になる。
- 値(`Method -> "Fourier"`):
  - 2 次元(p = 0)、32×32:渦と反渦の相関は、β = 0.8、距離 8 で 5.32×10⁻⁹。これは β̃ = 0.0317 での、path の両端の 2 点関数に等しい。
    β = 2/π では、距離 1、2、4、8、16 で 1.86×10⁻³、1.05×10⁻⁴、5.64×10⁻⁶、2.61×10⁻⁷、1.21×10⁻⁸。
    式は `exp(−4π²β (g(0) − g(r)))` × flux の sector の比で、無限の格子では遠くで `r^(−2πβ)` になる(渦の次元 πβ。β = 2/π で 2。
    双対な側の 2 点関数の次元は 1/(4πβ)。この漸近形はよく知られたもので、ここでは確かめていない)。
  - 3 次元(p = 1)、16³、β = 1:monopole と反 monopole の相関は、距離 1、2、4、8 で 1.39×10⁻³、2.54×10⁻⁴、1.06×10⁻⁴、7.96×10⁻⁵。
    距離を離しても 0 に近づかない(monopole のエネルギーが有限なため)。双対な側では、スカラー場の 2 点関数が遠くで定数に近づくことにあたる。
  - 4 次元(p = 1):自己双対な結合 β = 1/(2π) では、't Hooft loop は同じ形の Wilson loop に等しい。8⁴ の 2×2 の loop で、どちらも 0.013555。
  - Wilson loop と monopole の対を一緒に入れた例:16³、β = 1、(2,3) 平面の 4×4 の loop と、cube (0,1,1) と (4,1,1) に置いた対で
    `Q = (−2.51 − 5.19 i)×10⁻⁶`。双対な側(スカラー場の 2 点関数と、もとの Wilson loop に沿う渦の loop)と一致する。

確かめたこと:参照実装で、(a) ⋆ の性質(8 つの格子、93 個の cochain。整数の厳密な計算)、(b) Q の式が、このパッケージの Hodge 分解を使わない計算
(coboundary の正規方程式を解いて exact な部分を除き、閉じた整数の場を「類 × 整数の cocycle」として足す)と一致すること(21 例、差は 2×10⁻¹¹ 以下)、
(c) 双対性が、その直接の計算どうしで成り立つこと(差は 7×10⁻¹¹ 以下。式を経由しない)、式どうしで成り立つこと(90 例、8×10⁻¹² 以下)、
(d) 有理数の s、n での、位相つきの双対性、(e) 32×32、16³、8⁴ での一致。
Wolfram Language のテストでは、厳密な結合での 25 桁の一致(2×2×3、3×3、2×2×2×2)、機械精度の数での一致、電荷 1/2 の例、大きい格子での一致と参照実装の値を確かめる。

成り立つ範囲と、まだないもの:これは modified Villain 理論(monopole を禁じた自由場)での、厳密な双対性である。
元の Villain 模型(monopole を足し上げる)の 't Hooft 演算子は、monopole の気体の中に置くことになり、P が小さくないところでは、上と同じく配位の生成が要る。
θ 項を入れた分配関数と Wilson 演算子は次の項にある。θ 項のもとでの 't Hooft 演算子(dyon)と、Chern–Simons 項を入れた理論での双対性は、まだない。

**θ 項と SL(2, ℤ):4 次元のトーラス**(`VillainThetaFactor`、`VillainThetaDualCoupling`、`VillainThetaExpectation`。`reference/theta_reference.py` で確認)

4 次元のゲージ理論(p = 1)に θ 項を入れる。重みは `exp(−(β/2)|F|² + iθQ)`、`Q = (1/8π²) Σ F∪F`(`VillainThetaTerm` の和)。

- **monopole がなければ、θ は flux の sector にしか効かない**:`δn = 0` なので、a を含む項は全微分で、`Q = (1/2) Σ n∪n = Pf(z) = z₁₂z₃₄ − z₁₃z₂₄ + z₁₄z₂₃`
  (z は n の類。6 つの平面を貫く flux)。Q は整数なので、θ の周期は 2π である。
- flux の sector の和は、互いに補集合になる平面の対 (12, 34)、(13, 24)、(14, 23) ごとの積になる。`g = 2πβ`、`a = V/L_S²` として、対の和は

  `P_a = Σ_(m,n) exp(−πg(a m² + n²/a) + iθ m n) = √(a/g) Σ_(m,k) exp(−πa |k + mτ|²/g)`、`τ = θ/2π + i g`

  である(2 つ目は n についての Poisson の和公式)。`VillainThetaFactor[β, θ, dims]` は `Z(β, θ)/Z(β, 0) = Π P_a(θ)/P_a(0)` を返す。θ について偶で、周期 2π。
- **SL(2, ℤ)**:2 つ目の形は格子 `ℤ + ℤτ` の上の和で、`τ → τ + 1` と `τ → −1/τ` で変わらない。Gauss 積分の部分は β^(−3(V−1)/2) に比例するので、

  `Z(τ) (Im τ)^(3V/2)` が SL(2, ℤ) で不変、すなわち `Z(−1/τ) = |τ|^(3V) Z(τ)`

  が、4 方向の周期的な格子のすべて(辺の長さが違ってもよい)で成り立つ。3V は plaquette の数の半分で、θ = 0 では上の双対性 `Z(β) = (2πβ)^(−3V) Z(1/(4π²β))` になる。
  `VillainThetaDualCoupling[β, θ]` が `−1/τ` にあたる `{β′, θ′}` を返す。
- **Witten 効果(flux について)**:2 つ目の形では、平面 S を貫く磁束 m の sector で、補集合の平面の電束 k が `θ m/2π` だけずれている。
- Wilson 演算子:`VillainThetaExpectation[β, θ, s, dims]` は `exp(−G(s)/2β)` × flux の sector の比。完全な部分 G(s) は θ によらず、
  θ は sector の比にだけ入る(対の和に位相 `exp(−2πi(m x_S + n x_(S の補集合)))` を入れたものの比)。θ = 0 で `VillainExpectation` になる。θ について偶。
- **θ への依存は、有限のトーラスの効果である**:辺の長さが等しい格子では a = 1 で、比は辺の長さによらない。θ = π での値は、
  β = 0.1 で 0.7426、β = 1/(2π) で 0.9625、β = 0.3 で 0.99983、β = 1 では丸めの範囲で 1。体積に比例する θ 依存性はない(monopole がないため)。
  4⁴、β = 0.3 の 2×2 の Wilson loop は、θ = 0 で 0.1115986、θ = π で 0.1116050。

確かめたこと:参照実装で、(a) 閉じた整数の n と有理数の a について `Σ F∪F` が Pfaffian の式になること(27 個の場。厳密)、
(b) `Z(θ)/Z(0)` と Wilson 演算子の期待値が、定義からの計算(coboundary の正規方程式で exact な部分を除き、閉じた整数の場を「類 × 整数の cocycle」として足し、
Q はその cocycle の cup 積から取る)と一致すること(2⁴ と 2×2×2×3、26 例、差は 10⁻¹³ 以下)、
(c) `Z(τ)(Im τ)^(3V/2)` が `τ + 1`、`−1/τ` とその合成で変わらないこと(2⁴、2×2×2×3、3×2×4×2、4⁴、3×4×5×6 の 100 例、相対差 10⁻¹⁵)、(d) 対の和の 2 つの形の一致。
Wolfram Language のテストでは、参照実装の値との一致、周期、辺の長さによらないこと、2×2×2×3 と 4⁴ での SL(2, ℤ)、Wilson 演算子(厳密な G と Fourier 変換の G)を確かめる。

成り立つ範囲と、まだないもの:4 方向の周期的な格子の、monopole のない(modified Villain の)理論に限る。flux の sector の和は機械精度の数の直接の和である。
θ 項のもとでの 't Hooft 演算子(`δn ≠ 0` では θ 項は全微分でなくなる)は次の項にある。
トーラス以外の多様体(交差形式が偶でないと θ の周期は 4π になる)は扱っていない。

**θ 項のもとでの 't Hooft 演算子:Witten 効果**(`VillainWittenSurface`、`VillainDyonExpectation`。`reference/dyon_reference.py` で確認)

4 次元で、θ 項を入れたまま 't Hooft 演算子(`δn = δn₀`)を入れる。θ 項は、もう全微分ではない。

- 2-cochain u、v について `Σ(u∪v + v∪u) = 2⟨u, B v⟩`、`(B v)(y, S) = (sign(S, S′)/2)(v(y − e_S′, S′) + v(y + e_S, S′))`(S′ は S の補集合)。
  B は Hodge 双対 ⋆ とその逆の平均で、対称である。exact どうし、coexact どうし、調和なものと exact・coexact なものの間では 0 になる。
  `VillainWittenSurface[n, dims]` が `B n` を返す。
- したがって、F を exact な部分 u、coexact な部分 `−2π P_coexact n₀`、調和な部分に分けると、`Q = −(1/2π)⟨u, B n₀⟩ + Pf(z + σ)` で、u についての Gauss 積分から

  `Q_(β,θ)(s, n₀) = exp(−G(s − (θ/2π) B n₀)/2β − 2π²β E(n₀) − 2πi Φ(s, n₀)) × (flux の sector の比)`

  になる(`VillainDyonExpectation[β, θ, s, n, dims]`。s を省くと 't Hooft 演算子だけ)。flux の sector の和は、対ごとに `M = m + σ_S`、`N = n + σ_S′` として
  `exp(−πg(a M² + N²/a) + i ε θ M N − 2πi(M x_S + N x_S′))` の和(ε は対 (13, 24) で −1、ほかで +1)。
- **Witten 効果**:monopole は電荷 θ/2π を持つ。格子の上では、面 `−(θ/2π) B n₀` の Wilson 演算子として付き、電荷は、n₀ の双対の 2 つの写し
  (互いに、すべての方向に 1 歩ずれている)に半分ずつ乗る。't Hooft loop は、その電荷の Coulomb エネルギー `(θ/2π)² G(B n₀)/2β` だけ抑えられ、
  Wilson 演算子との間には `exp((θ/2πβ)⟨P_exact s, B n₀⟩)` という、位相でない相互作用が出る。
- **θ → θ + 2π は厳密である**:`Q_(θ+2π)(s, n₀) = (−1)^(Σ n₀∪n₀) Q_θ(s − B n₀, n₀)`。monopole が電荷を 1 単位取り込む。
  `B n₀` は半整数の cochain なので、`s − B n₀` は整数の電荷の Wilson 演算子ではない(2 つの位置に 1/2 ずつ)。
- 値:4⁴、β = 0.3 で、2×2 の長方形の双対の 't Hooft loop(`E = 1.3125`、`G(B n₀) = 0.65625`)は、θ = 0、π/2、π、2π で
  3.04×10⁻⁴、2.84×10⁻⁴、2.31×10⁻⁴、1.01×10⁻⁴。

確かめたこと:参照実装で、(a) B の恒等式、対称性、exact どうしで 0 になること(整数の厳密な計算)、
(b) Q が定義からの計算(coboundary の正規方程式による Gauss 積分。閉じた整数の場は「類 × 整数の cocycle」として足し、θ 項は実際の場の cup 積から取る)と一致すること
(2⁴ と 2×2×2×3、32 例、差は 10⁻¹⁴ 以下)、(c) θ = 0 で上の 't Hooft 演算子の式に、n₀ = 0 で上の θ 項の式になること、(d) θ → θ + 2π の関係(18 例、差は 10⁻¹⁵ 程度)。
Wolfram Language のテストでは、B の値と恒等式、参照実装の値との一致、θ = 0 での `VillainTHooftExpectation` との一致、
θ → θ + 2π の関係(`Σ n∪n` が奇数で、符号が −1 になる例)を確かめる。

成り立つ範囲と、まだないもの:4 方向の周期的な格子に限る。機械精度の数で、Fourier 変換を使う。
**θ ≠ 0 での、演算子を含む S 変換(τ → −1/τ)は確かめていない**。この θ 項では、monopole に付く電荷の面が `⋆n₀` そのものではなく、2 つの並進の平均 `B n₀` なので、
上の「演算子を含む双対性」の形のままでは成り立たないはずである(分配関数の SL(2, ℤ) は、上のとおり厳密)。
自己双対性を厳密に保つ θ 項の作り方は arXiv:2201.09468 にあり、作用は局所的だが超局所的でなくなる。その構成とは、まだ照合していない。

**背景場と 1-form 対称性のアノマリー**(橋の `ChernSimonsOneFormAnomalyQ` は 6 節。`reference/cech_reference.py` で確認)

- `L_k(a, n, φ) = L_(kN²)(a/N, n/N, Nφ)`:level k の理論は、level kN² の理論で flux を Z/N まで許したものである(N = 2 が上の level 4k)。
- level K の理論に Z_N の 2-form 背景場 B を flux `n + B/N` として入れると、inflow の恒等式の `Kπ Q(n)` は

  `Kπ [ Q(n) + X(n, B)/N + Q(B)/N² ]`、`X(n, B) = n∪B + B∪n + n∪₁δB + B∪₁δn`

  になる。`X = 2 B∪n − δ(n∪₁B) + δn∪₁B + 2 n∪₁δB + B∪₁δn` なので、n が閉じていて δB が N の倍数なら、
  N が K を割るとき、交差項は全微分と 2π × 整数である。
- 残るのは `2π (K/2N²) Q(B)` で、平坦な Z_N 場の上では 6 節の `(p/2N) P(B)`、p = K/N に 1 を法として一致する。
  電荷 K/N の線の類で、その spin は K/2N² である。
- spin が 0 なら対称性はゲージ化でき(結果は level K/N²)、1/2 なら spin 構造が要り(level K/N² が奇数)、
  それ以外ではゲージ化できない。K = kN² では spin は k/2 で、k の偶奇だけで決まる。

**Čech–de Rham の形**(`VillainPatchPrimitive`、`CechDeRhamConnection`、`CechDeRhamTransition`、`CechDeRhamChern`、`CechDeRhamCocycleQ`、
`CechDeRhamChernNumbers`。`reference/cech_reference.py` で確認)

Y. Ikeda の格子 Deligne–Beilinson コホモロジー(arXiv:2601.15939)は Čech–de Rham 型で、patch は格子の単位立方体
(双対格子の点を中心とする立方体)である。三次元トーラスの上の次数 2 の類は 3 つ組

- `A_p`:立方体 p の link の上の実数値 1-cochain
- `Λ_pq`:2 つの立方体の交わりの site の上の実数値 0-cochain
- `N_pqr`:共通点を持つ 3 つの立方体に対する整数

で、`A_q − A_p = dΛ_pq`、`Λ_qr − Λ_pr + Λ_pq = −N_pqr`、N が Čech cocycle、を満たすものである
(同論文の式 (4.14)〜(4.17)、(5.4)、(7.48) の規約。接続の周期は 1)。同論文は、modified Villain 形式の変数との
cocycle の段階での対応を与えておらず、Villain 形式で Λ を省ける理由は明らかでないとしている。

平坦な Villain 場 (a, n) からは、降下でこの 3 つ組が作れる(立方体は最小の角 p で表す。辺の長さは 3 以上):

1. 各立方体の上で `δm_p = n` を解く(`VillainPatchPrimitive`)。立方体は可縮で n は閉じているので整数の解があり、
   link の木の上で 0 になるものを取る。`A_p = a/2π − m_p` と置く。
2. 交わりの上で `m_p − m_q` は閉じているので、`δΛ_pq` と書ける。Λ_pq は、交わりの最小の角からの道に沿った和(整数)である。
3. 3 つの立方体の共通部分の上で `Λ_qr − Λ_pr + Λ_pq` は定数になり、その符号を変えたものが N_pqr である。

確かめていること(参照実装で 3×3×3 と 3×4×5 のトーラス。Wolfram Language のテストは 3×3×3):

- 3 つの条件と、`δA_p = F/2π`(曲率は patch に依らない)。n が閉じていなければ、1 の段階で失敗する。
- **N の類は Chern 類である**:脈体の中で三角形分割した座標トーラスの上の N の和(`CechDeRhamChernNumbers`)は、n の flux(`THooftFlux`)に等しい。
- **Λ と N は n だけの関数である**:modified Villain 形式に遷移関数が現れないのは、大域的な整数の場 n が、遷移関数 Λ と
  三重の重なりの整数 N を、coboundary を除いてすでに決めているからである。ゲージ変換 `a → a + δλ` は A_p を `d(λ/2π)` だけ変え、Λ と N を変えない。
  m_p と Λ は整数なので、閉じた道に沿った holonomy は、どちらの形でも 1 を法として `Σ a/2π` である。

**星積と積分**(`CechDeRhamTriple`、`CechDeRhamFundamentalCycle`、`CechDeRhamStarIntegral`、`CechDeRhamGaugeTransform`、
`CechDeRhamLargeGauge`、`CechDeRhamAnomaly`。
`reference/star_reference.py` で確認)

2 つの 3 つ組 (A, Λ, N)、(A′, Λ′, N′) の星積(同論文 7 節の形:前の因子が前の patch、後の因子が後の patch を取り、patch を 1 つ共有する)は

| 成分 | 式 | 置かれる場所 |
|---|---|---|
| (3, 0) | `A_p ∪ dA′_p` | 立方体 p |
| (2, 1) | `Λ_pq ∪ dA′_q` | p と q の交わりの plaquette |
| (1, 2) | `N_pqr A′_r` | 3 つの交わりの link |
| (0, 3) | `N_pqr Λ′_rs` | 4 つの交わりの site |
| (−1, 4) | `N_pqr N′_rst` | 整数(積分には寄与しない) |

である。cocycle 条件から、Čech の coboundary `δ̌`(順序のついた組の上)と格子の coboundary `d` について
`δ̌ω₃₀ = dω₂₁`、`δ̌ω₂₁ = −dω₁₂`、`δ̌ω₁₂ = dω₀₃`、`δ̌ω₀₃ = −N N′` が出る。したがって積分は、

    ∂σ₃₀ + ∂̌σ₂₁ = 0,   ∂σ₂₁ − ∂̌σ₁₂ = 0,   ∂σ₁₂ + ∂̌σ₀₃ = 0

を満たす鎖 `σ₃₀ + σ₂₁ + σ₁₂ + σ₀₃`(`σ_ij` は「次元 i の cell と、それを含む j+1 個の立方体」の整数係数の和)との対で、
1 を法として定まる。この鎖(`CechDeRhamFundamentalCycle`)は錐で作る:`σ₃₀` は「立方体 x を、それ自身の中で」の和で、
次の段は、前の段の境界に現れる各 cell に、**その cell の基点を最小の角とする立方体を最後の patch として付け加えた**ものである。
積が消える項(N と Λ は交代的)を落とすと、1 つの site あたり 1 + 3 + 6 + 6 項で、係数はすべて ±1 になる:

- `σ₂₁`:x にあって μ に垂直な plaquette を、立方体 `(x − e_μ, x)` の中で、係数 `(−1)^(μ−1)`
- `σ₁₂`:link (x; μ) を、`(x − e_α − e_β, x − e_β, x)` の中で係数 `(−1)^(μ−1)`、`(x − e_α − e_β, x − e_α, x)` の中でその逆符号(α < β は μ 以外の方向)
- `σ₀₃`:site x を、x で終わる link (x − e_μ; μ) の 2 項それぞれの最後に立方体 x を付け加えたものの中で、同じ係数

`σ₃₀` と `σ₂₁` は同論文の式 (7.36)、(7.38) と一致する。`σ₁₂` と `σ₀₃` は、項の数(各 6 項)は同じだが、同論文の (7.41)、(7.43) とは別の鎖である
(下の「同論文の式との照合」)。ここでの符号は上の 3 つの条件で決めてあり、その条件自体を順序のついた鎖の上で確かめている。

確かめていること(参照実装で 3×3×3、3×3×4、3×4×5。Wolfram Language のテストは 3×3×3):

- **1 を法として定まる**:ゲージ変換 `A_p → A_p + dξ_p`、`Λ_pq → Λ_pq + ξ_q − ξ_p − m_pq`、`N → N + δ̌m`(`CechDeRhamGaugeTransform`)で、
  ξ だけなら 4 つの寄与の間で値が移るが合計は変わらず、整数 m があると合計は整数だけ変わる(どちらの因子を変換しても)。
- **平坦な Villain 場の 3 つ組の上では、項ごとに Villain の式になる**:(a, n) と (b, n′) について 4 つの寄与は、等式として

      Σ (a/2π) ∪ (F_B/2π),   0,   −Σ n ∪ (b/2π),   0

  である。(2, 1) と (0, 3) が消えるのは、Λ が鎖の各 plaquette・site の基点で 0 になるからで、(3, 0) と (1, 2) に m_p が現れないのは、
  m_p が立方体の基点から出る link の上で 0 だからである(どちらも、上の木のゲージと「最後の patch は基点の立方体」という鎖の選び方による)。
  したがって**積分は `(1/2π) Σ VillainConnection[DeligneProduct[A, B]]` に等しい**。v0.13.0 以来の `DeligneProduct` は、
  降下したあとの星積そのものである。A = B なら `(1/2π) Σ VillainChernSimons[2]`、すなわち level 2 の作用で、
  同論文の「level 2k の作用は `∫ k a⋆a`」と合う。
- **偶数 level と奇数 level**:level 2j の重みは `exp(2πi j ∫A⋆A)` で、類の関数である。`∫A⋆A` の半分は 1 を法として定まらない:
  大きなゲージ変換 `(a + 2πm, n + δm)` と (a, n) はゲージ同値な 3 つ組を与えるが、積分は `−Σ q(m, n)` だけ違い、これは奇数になりうる
  (テストでは 17)。上の「奇数 level」の障害と同じものが、Čech–de Rham の側では「積分が 1 を法としてしか定まらない」こととして現れる。
- **アノマリーの Čech の形**(`CechDeRhamAnomaly`):同じゲージ変換 (ξ, m) を `∫A⋆A` の両方の因子に施すと、積分は

      −⟨ m∪N + N∪m + δ̌m∪m , σ₀₃ ⟩,   (m∪N + N∪m + δ̌m∪m)_pqrs = m_pq N_qrs + N_pqr m_rs + (δ̌m)_pqr m_rs

  だけ変わる(∪ は Čech の cup 積。ξ には依らない)。格子の上の `q(m, n) = m∪n + n∪m + δm∪m`(閉じた n では ∪₁ の項は消える)と同じ形である。
- **大きいゲージ変換は 3 つ組のゲージ変換である**(`CechDeRhamLargeGauge`):`(a + 2πm, n + δm)` の 3 つ組は、(a, n) の 3 つ組を

      ξ_p(x) = 立方体 p の木に沿った p から x までの m の和,   m̌_pq = (ξ_q − ξ_p)(交わりの最小の角)

  でゲージ変換したものに、関数として一致する。この m̌ について上の対は `Σ q(m, n)` に等しい(テストでは 17)。
  Villain の側の障害と Čech–de Rham の側の障害は、降下で互いに移る同じ整数である。
- **格子の上では 2 つの因子について対称でない**:`I(A, B) − I(B, A) = −Σ (F_A/2π) ∪₁ (F_B/2π) + Σ n ∪₁ n′`。
  どちらかの曲率が 0 なら 1 を法として対称である。∪ が ∪₁ を除いてしか可換でないことの現れで、`DeligneSwapGauge` の m(`n∪₁n′`)と
  `DeligneSwapDefect`(`F_A∪₁F_B` の項)を積分したものにあたる。

成り立つ範囲:辺の長さが 3 以上の三次元トーラス、平坦な場(`δn = 0`。monopole があると降下の最初の段階で失敗する)。

**鎖の site は三角形分割である。その上の符号**(`CechDeRhamSpinStructureSign`、`CechDeRhamCupOnePairing`。`reference/kuhn_reference.py` で確認)

`σ₀₃` に現れる立方体の 4 つ組は

`(x − e_a − e_b − e_c, x − e_b − e_c, x − e_c, x)`((a, b, c) は (1, 2, 3) の並べ替え。係数は置換の符号)

で、双対の立方体 1 個を 6 個の四面体に分ける三角形分割(Kuhn、Freudenthal)の四面体である。頂点は対角線に沿って順序づけられている。
これは閉じた 3 次元多様体で(四面体 6V 個、三角形 12V 個でそれぞれ 2 つの四面体の面、辺 7V 本)、`σ₀₃` はその基本 cycle である。
したがって上の Čech の形のアノマリーは、この三角形分割の上の**単体の** `q(m, N) = m∪N + N∪m + δm∪m` の和で、m は辺の上、N は三角形の上の値だけで決まる。

2 を法とする 2-cocycle N の上に、符号 ž を次のように置く(`CechDeRhamSpinStructureSign[dims, {s12, s13, s23}][N]`):
N の Chern 数(2 を法として)を flux に持つ `THooftFluxCochain` を n₀ とし、`N = N(n₀) + δm` を 2 を法として解いて、
`ž(N) = z(n₀) (−1)^(Σ q(m, N(n₀)))`。確かめていること(参照実装で 3×3×3 と 3×3×4。8 個の spin 構造):

- **解 m の取り方に依らない**。N が cocycle でなければ値はない。
- **z の拡張である**:平坦な Villain 場の cocycle の上で `ž(N(n)) = z(n)`(`SpinStructureSign`)。
- **(i)**:`ž(N + δm) = ž(N) (−1)^(Σ q(m, N))`。したがって k が奇数のとき、`exp(iπk ∫A⋆A) · ž(N)^k` は 3 つ組のゲージ変換で不変である。
  奇数 level の重みが、Čech–de Rham の側でも、降下の像に限らず定まる。
- **(ii)**:`ž(N + N′) = ž(N) ž(N′) (−1)^(Σ N∪₁N′)`。ここで ∪₁ は Steenrod の単体の ∪₁(5 節)で、
  2 を法として `(N∪₁N′)(pqrs) = N(prs)N′(pqr) + N(pqs)N′(qrs)`(`CechDeRhamCupOnePairing`)。
- **降下は ∪₁ の対を保つ**:`Σ N(n)∪₁N(n′) = Σ n∪₁n′`(2 を法として)。立方格子の ∪₁(Chen–Tata)と単体の ∪₁(Steenrod)が、降下で対応する。

つまり、立方格子の上の条件 (i)・(ii) は、双対格子の三角形分割の上の同じ形の条件(単体の ∪ と ∪₁ で書いたもの)に移る。

**三角形分割の上の局所的な式:Gu–Wen の Grassmann 積分と w₂**(`CechDeRhamGrassmannSign`。`reference/kuhn_reference.py` で確認)

上の ž は方程式を解いて決めたものだが、局所的な式がある。N が奇数の三角形ごとに、それを面に持つ 2 つの四面体に 1 つずつ Grassmann 変数を置く。
四面体 `(v0, v1, v2, v3)` の面を `f_i`(v_i を除いたもの)とし、奇数の面の変数を

- 係数が +1 の四面体では `f0, f2, f1, f3` の順
- 係数が −1 の四面体では `f3, f1, f2, f0` の順

に掛ける(Gu–Wen の順序)。三角形の 2 つの変数の対は、「その三角形が `f_i` で (係数)·(−1)^i = +1 になる四面体の変数、もう一方の変数」の順の積に対して
重み 1 で積分する。`σ_K(N)` は変数を対に並べ替える置換の符号である(`CechDeRhamGrassmannSign[dims][N]`)。確かめていること:

- **順序**:向きごとの 4 面の並べ方の組 576 通りのうち、(ii) を満たすのは 32 通りで、上の順序はその 1 つである(3×3×3)。
- **w₂ の代表は「すべての辺の和」である**:`σ_K(N + δm) = σ_K(N) (−1)^(Σ q(m, N) + Σ_すべての辺 m)`。ずれは m について線形で N に依らず、
  その鎖 w は三角形分割のすべての辺の和である(各頂点に 14 本の辺が集まるので cycle)。立方格子の Grassmann 積分ではこの項は現れなかった。
- **spin 構造は、境界が w の鎖である**:三角形 `(p, p + e_μ, p + e₁ + e₂ + e₃)`(μ = 1, 2, 3)の和 E は、2 を法として `∂E = w` を満たす。
  したがって `σ_K(N) (−1)^(Σ_E N)` は (i)・(ii) を満たす。境界が w の鎖の取り方が spin 構造の取り方である。
- **8 個の ž に一致する**:この E では、どの大きさでも 3 方向に周期的な spin 構造の ž になり、Chern 数が奇数の平面ごとに h_ρ を掛けると
  境界条件 h の ž になる:`CechDeRhamGrassmannSign[dims, SpinStructureHolonomy[s]][N] = CechDeRhamSpinStructureSign[dims, s][N]`
  (参照実装で 3×3×3、3×3×4、4×4×4、3×4×5)。立方格子の `GuWenGrassmannSign` と同じ形の主張である。

これで、奇数 level の符号は、立方格子の上でも、双対格子の三角形分割の上でも、局所的な式で書けた。ここで確かめたのは三次元トーラスのこの三角形分割だけで、
一般の三角形分割された多様体での w₂ の代表の式(文献では branching structure から決まる)とは照合していない。

**同論文の式との照合**(`LatticeDBCycle`、`LatticeDBStarIntegral`、`CechDeRhamHalfIntegral`。`reference/latticedb_reference.py` で確認)

同論文(arXiv:2601.15939 の第 1 版)の式をそのまま実装して、上の構成と比べる。同論文の patch `x_(s₁s₂s₃)`(中心が `x + s/2` の立方体)は、最小の角が `x + (s − 1)/2` の立方体である。

- **積の定義の違い**:同論文の積 (6.2)、(6.9) は、patch の全順序を 1 つ決め、各単体の patch をその順に並べ替えて(置換の符号を掛けて)から、
  「前の因子が前の patch、後の因子が後の patch」の積を取る。上の構成は、鎖の各項が patch を並べた順をそのまま使う。
  これは並進不変な局所的順序(branching structure)にあたり、トーラスの上では全順序からは来ない。
- **鎖の違い**:同論文の L³ の cycle (7.36)〜(7.43) は、`σ₃₀` と `σ₂₁` が上の鎖と同じで、`σ₁₂` と `σ₀₃` は別の鎖である。
  その `σ₀₃` の四面体は、双対の立方体を「体対角線 `x₊₋₋`–`x₋₊₊` のまわりの 4 個と、角 `x₋₊₋`、`x₊₋₊` の 1 個ずつ」に分ける三角形分割で、
  上の Kuhn の分割とは四面体を 1 つも共有しない。どちらも閉じた 3 次元多様体である。
- **(7.43) の符号**:(7.36)、(7.38)、(7.41) は条件 `∂σ₃₀ + ∂̌σ₂₁ = 0`、`∂σ₂₁ − ∂̌σ₁₂ = 0` を満たし、`∂σ₁₂` は (7.42) の中段の式に一致する。
  一方、印刷された (7.43) の `σ₀₃` は `∂̌σ₀₃ = +∂σ₁₂` を満たし、3 つ目の条件 `∂σ₁₂ + ∂̌σ₀₃ = 0` とは符号が逆になる((7.42) の最後の等号)。
  全体の符号を逆にすると 3 つの条件が成り立つので、`LatticeDBCycle` はその符号で入れてある。印刷どおりの符号では、積分は実数の ξ による
  ゲージ変換で変わる(テストの例で −6/5)。Λ が整数値の場合(Villain 場の降下の像)には、この違いは 1 を法として見えない。
- **積分は 1 を法として一致する**(`LatticeDBStarIntegral`):同論文の cycle と積(辞書式順序、乱数で決めた全順序、上の局所的順序のどれでも)で
  計算した積分は、ξ で不変、整数 m で整数だけ変わり、`CechDeRhamStarIntegral` の合計と整数だけ違う。
  差の整数は順序の取り方に依り、奇数にもなる。したがって「積分の半分」は branching structure に依り、奇数 level の符号 z は
  branching structure ごとに決まるものである(Gu–Wen の積分が branching structure に依るのと同じ事情)。
- **(13.1)**:同じゲージ変換を両方の因子に施したときの `∫a⋆a` の変化は `−⟨n⌣m + m⌣n + m⌣δm, σ₀₃⟩` で、同論文の式 (13.1) の形である
  (どちらの鎖でも、どの順序でも。`σ₀₃` は条件を満たす符号のもの)。閉じた鎖の上では `m⌣δm` と `δm⌣m` の和は等しく、`CechDeRhamAnomaly` は後者で書いてある。
- **半整数の積分 (7.53)**(`CechDeRhamHalfIntegral`):`H(ω, η) = (1/2)[∫ω⋆η + ∫η⋆ω + ⟨N⌣₁N′, σ₀₃⟩]` は、どちらの因子のゲージ変換でも
  整数だけ変わる(∪₁ の項がないと半整数だけ変わりうる。テストの例で 3/2)。`H(ω, ω) = ∫ω⋆ω`(1 を法として)。
  上の「2 つの因子について対称でない」の式と合わせると、平坦な Villain 場について

      H(A, B) = I(B, A) − (1/2) Σ (F_A/2π) ∪₁ (F_B/2π)   (1 を法として)

  である。対称化して残るのは、ゲージ不変な局所項 `F_A∪₁F_B`(`DeligneSwapDefect`)の半分だけである。
- **framing のある Wilson line**:B を接続 0、flux −b(b は双対格子の曲線の Poincaré 双対)の場とすると、
  `H(A, B) = (1/2π) Σ W_b(a, n)`(1 を法として)。同論文の表 1 の framing のある Wilson line `πi∫(η⋆a + a⋆η + …)` は、
  arXiv:2303.06160 の framing のある Wilson loop(`VillainFramedWilsonLoop`)と同じものである。

同論文の 11.5 節は、Villain 形式との対応を cocycle の段階で示すのは難しいこと、Villain 形式で Λ を省ける理由と曲率の定義の違いが明らかでないことを挙げている。
ここでの計算が示すのは次のことである:降下(Villain 場 → 3 つ組)が cocycle の段階の写像を与える。Λ と N は n から決まる(省かれているのではなく、n に含まれている)。
曲率は `δA_p = F/2π` で同じものである。作用、大きいゲージ変換、アノマリー、framing のある Wilson line は、この写像で 1 を法として対応する。
逆向き(一般の 3 つ組から Villain 場を作ること)はまだしていないので、2 つの定式化が同値であることを示したわけではない。

まだしていないこと:Čech–de Rham の類から Villain 場への逆向きの写像。同論文の cycle と全順序の積に合わせた符号 z を作ること(branching structure への依り方)。
同論文の式のうち照合したのは (6.2)、(6.9)、(6.15)、(7.9)、(7.36)〜(7.43)、(7.48)、(7.53)、(13.1) と表 1 の一部で、ほかの節(Hodge 分解、経路積分、12 節)は照合していない。

補正項の探索は 3.8 節にある。

**Xu–Chen の格子 Chern–Simons–Maxwell 理論との照合(その 1)**(`CoboundaryPseudoDeterminant`、`TorusReidemeisterTorsion`、6 節の層の `GaussMilgramSum`。`reference/xuchen_reference.py` で確認)

非可換ゲージ群の Villain 化(7 節の大きな目標)の手前の段階として、U(1) の側で、Xu–Chen(arXiv:2410.11034、arXiv:2601.04318)の式を、ここにある関数のテストにする。
今回は、力学を使わずに確かめられる 2 つである。

- **(5.12) の Reidemeister torsion**(arXiv:2410.11034):3 次元のトーラスで `R = det′(d₂) det′(d₀)/det′(d₁) = 1`、`det′(d₂) = det′(d₀ᵀ)`(det′ は 0 でない固有値の積)。
  ここでは、d 方向の周期的な格子で `det′(d_kᵀ d_k) = (Vτ)^binom(d−1, k)`(V は site の数、τ は全域木の数。k = 0 は行列木定理)なので、
  `det′(d_k)` の交代積は `(Vτ)^(Σ(−1)^k binom(d−1, k)/2)` で、d ≥ 2 なら指数が 0 になる。`binom(2, 2) = binom(2, 0)` が `det′(d₂) = det′(d₀)` にあたる。
  2×2×2 では `det′(d_kᵀ d_k)` = 393216、154618822656、393216。同論文は「トーラスの cohomology に torsion がないので R = 1」と説明しており、ここでの値と合う。
- **Gauss–Milgram の和**(arXiv:2601.04318 の (2)):`Σ e^{2πi h} = √N e^{2πi c/8}`。U(1) の偶数 level k では、線 j の spin が j²/2k で、和は `√k e^{2πi/8}`(c = 1 mod 8)。
  同論文が格子で得る位相 2π/12 のうち、2π/8 の部分がこの和から来る(残りの 2π/24 は力学の側で、まだ扱っていない。位相の符号の規約は照合していない)。
  奇数 level では、線は 2k 本あり、和は 0 になる(線 k が透明な fermion であるため。spin 構造が要ることと合う)。

- **作用と 1-form のゲージ変換**(arXiv:2410.11034 の (2.6)、(2.8)、(2.9)。v0.42.1):同論文の `S_CS = (k/4π) Σ[A∪dA − A∪2πs − 2πs∪A]` は、
  `VillainChernSimons[k]` から ∪₁ の項 `−(k/2) a∪₁δn` と Lagrange 乗数の項 `φ∪δn` を除いたものに、cochain として等しい
  (同論文の s がここでの n、Lagrange 乗数 λ が φ。同論文は `ds = 0` を課すので、∪₁ の項は現れない)。
  変換 `A → A + 2πn、s → s + dn`(同論文の n は、ここでの `VillainLargeGaugeTransform` の m)での変化は、s が閉じていなくても、cochain として
  `−(k/2) δ(n∪A) − kπ(n∪s + s∪n + dn∪n)` である。これは (2.9) の式で、`ChernSimonsLargeGaugeAnomaly` の q(m, n) から ∪₁ の項を除いたものに等しい。

- **T³ の分配関数と基底状態の縮退**(arXiv:2410.11034 の 5 節。v0.43.0。`ChernSimonsMaxwellLogPartitionFunction`、`ChernSimonsMaxwellDegeneracy`。
  `reference/csmaxwell_reference.py` で確認):偶数 level k ≠ 0、`β = 1/e²`、測度 `da/2π` の Chern–Simons–Maxwell 理論((2.11))を 3 次元のトーラスで計算する。
  - flux の類は 0 だけが残る:平坦な a(holonomy θ)と類 z の n について、Chern–Simons 項は `−k Σ θ_ρ z` の形で、holonomy の積分が z = 0 以外を消す。
  - Gauss 積分:上の「分配関数」の項と同じ格子の行列式を使うと、`Z = √det′(d₀ᵀd₀) / √det′(2πM)`、`M = β dᵀd − (ik/4π) C`(C は `Σ a∪da` の対称な形)で、
    同論文の (5.10) になる。運動量空間では M(q) は 3×3 で、ゲージ変換の方向が零固有値、残りの 2 つの積は主小行列式の和。
    `log Z = −(1/2) Σ_(q≠0) log f(q)`、`f(q) = det′(2πM(q))/λ(q)`(λ は Laplacian の固有値)。`q → 0` で `f → k²` で、これが (5.15) の `Z = |k| e^(−Σ h(q))` の |k| にあたる。
  - **縮退を数値で読む**:`Z(L) = g e^(−E₀L)(1 + …)` なら `Z(L)^(L+1)/Z(L+1)^L → g`。空間 3×3、β = 1 で、
    k = 2:L = 8、16、32 で 2.594、2.0647、2.00068。k = 4:4.101、4.00091、4.00000005。k = 6:6.0093、6.000004、6.0000000。
    補正は `e^(−mL)`(m は k/(2πβ) の程度)で、β = 0.3、k = 2 では L = 16 で 2.0000001、β = 3 では L = 32 でまだ 2.31。空間が 4×4、3×5 でも同じ値に近づく。
  - 確かめたこと:(a) 平坦な場と flux の類の Chern–Simons 項(厳密)、(b) 運動量空間の det′ の積が、位置空間の行列式
    `det(M + KKᵀ)/det(KᵀK)`(K は閉じた 1-cochain の基底)と一致すること(2×2×2、2×2×3、3×3×3。複素有理数で厳密に計算したものと 10⁻¹⁴)、
    (c) k = 0(すべての flux の類が寄与する)で、同じ計算が modified Villain の分配関数を再現すること(10⁻¹⁶)、(d) `f(q) → k²`。
  - **奇数 level**(v0.44.0):重みに fermion の符号 `z[n]^k` が掛かる((2.10)、(2.11)。z は下の `ChenFermionSign` = `GuWenGrassmannSign`)。
    z は `a → a + 2πm、n → n + δm` での Chern–Simons 項の変化 `(−1)^(kΣq)` を打ち消すので、holonomy の積分は同じように z ≠ 0 の類を消し、
    類 0 では n = δm の重みが「n = 0、a − 2πm」の重み(z = 1)に等しい。したがって同じ式になり、spin 構造にもよらない。
    縮退は |k|:空間 3×3、β = 1、L = 32 で k = 3 は 3.000007、k = 5 は L = 16 で 5.00007。k = 1(可逆な理論)は β = 0.3、L = 32 で 1.0000004。
  - 成り立つ範囲:k ≠ 0 での規格化は「Gauss 積分の核と flux の類の和だけが k = 0 から変わる」という導出によるもので、
    コンパクトな積分の独立な数え上げはしていない(縮退が整数 |k| になることが、規格化の確認になっている)。Z が正の実数であることは、計算した場合について数値で見ただけである。
    Z が正であることと、同論文の (5.13)〜(5.15) の形は、v0.48.0 で確かめた(次の項)。エッジのスペクトルとは照合していない。

- **bulk のスペクトルと、分配関数の閉じた式**(v0.48.0。`ChernSimonsMaxwellInversePropagator`、`ChernSimonsMaxwellDecayFactor`。
  `reference/csbulk_reference.py` で確認。同論文の 3 節と (5.13)〜(5.15)):ゲージ方向を除いた M(q) の 2 つの固有値の積は
  `det′ M(q) = β² λ(q) G(q)`、`G(q) = λ(q) + m² (1 + cos(q₁+q₂+q₃))/2`、`λ(q) = Σ(2 − 2cos q_μ)`、`m = k/(2πβ)`
  (乱数で選んだ q、β、k で 10⁻¹⁵。同論文の (3.6)、(3.7) の Euclid 版で、3 方向の格子間隔が同じ場合。m は同論文の mc² = ke²/2π)。
  - **分配関数**:`log Z = log|k| − Σ_q [log(2πβ) + (1/2) log G(q)]`(和は q = 0 を含む。同論文の (5.15))。
    行列式から計算する `ChernSimonsMaxwellLogPartitionFunction` と 10⁻¹³ で一致する(偶数・奇数・負の level)。
    どの因子も正なので **Z は正**である(v0.43.0 では数値で見ただけだった)。q = 0 の因子が k² で、縮退 |k| はここから出る。
  - Maxwell 項がないと G は `1 + cos(q₁+q₂+q₃)` に比例し、`q₁+q₂+q₃ = π` で零になる(下の項で数えた 400 個の運動量)。
  - **1 つの軸に沿った減衰**:`q₂ = q₃ = 0` での 1/G の Fourier 変換は、厳密に `ρ^{|r|}/(2|m|)`、`ρ = (2 − |m|)/(2 + |m|)`。
    |m| < 2 では符号を変えずに減り(|m| が小さいと `e^{−|m| r}`。連続理論の相関長 2πβ/|k|)、|m| > 2 では 1 歩ごとに符号を変えながら減る(|m| が大きいと長さ |m|/4)。
    **|m| = 2、つまり β/|k| = 1/(4π) ≈ 0.0796 で ρ = 0** になる。下の Wilson loop の項の「補正が最も小さいのは β/k = 0.1 の付近」と「2 つの長さ」は、これで説明がつく。
    絡みの位相の補正を、距離 4(20³)と距離 7(32³)で比べると、β/k = 0.05 で +0.01291 と −0.000164(比は ρ³ = −0.0119 の 1.07 倍。符号が変わるのは ρ < 0 のため)、
    β/k = 0.25 で −0.188 と −0.0298(比は ρ³ = 0.138 の 1.14 倍)。2 つの格子で loop の大きさが違うので、一致はこの程度である。
    β/k = 0.1 では補正そのものが小さく(−7.8×10⁻⁴ と −2×10⁻⁶)、比は ρ³ の 1.9 倍。
    同論文の 7.1 節が挙げる長さ ke²/2π は、ここでの m にあたる。軸に沿った厳密な値は、|m| が大きいとき |m|/4 で、係数が違う(向きの違いかもしれない。確かめていない)。
  - 同論文の (3.7) は、PDF から取り出した文字列では `cos(q_x + q_y + ω)` となっているが、(3.5) と本文は `q_x + q_y − ω` であり、ここでの計算(Euclid で q₁+q₂+q₃)は後者に合う。
    誤植と考えられる(2026-12-01 に PDF の本文で確認済み:(3.7) の直後の文は `(1 + cos(q_x + q_y − ω))/2` と書いており、定義 `q_μ = (−ω, q_x, q_y)` に合うのは −ω の方である。
    2 つの形は ω → −ω、同じことだが (q_x, q_y) → −(q_x, q_y) で移り合う。記録は `docs/DISCREPANCIES.md` の 1)。
  - まだないもの:Lorentz 符号と、時間と空間の格子間隔が違う場合(c ≠ 1)の分散関係、重力アノマリー(同 6 節)。エッジのモードは次の項。

- **境界とカイラルなエッジのモード**(v0.49.0。`ChernSimonsMaxwellEdgeMode`。`reference/csedge_reference.py` で確認。同論文の 4 節と (6.20)〜(6.22)):
  半空間 x₃ ≥ 0 で、境界の面の上の field strength を 0 とする(同 4 節の、同次の Dirichlet 条件)。
  `A(x) = a z₁^{x₁} e^{i q₂ x₂} z₃^{x₃}`、|z₃| < 1、F₁₂ = 0 という形のモードは、ゲージ変換を除いて a = (0, 0, 1) で、
  運動方程式は、複素の運動量に解析接続した核の第 3 列 `M(q)(0,0,1)ᵀ = 0` になる。その第 3 成分は `β(4 sin²(q₁/2) + 4 sin²(q₂/2)) = 0` なので、
  - `sin(q₁/2) = ± i sin(q₂/2)`、つまり `z₁ = e^{iq₁} = e^{∓2 asinh(sin(q₂/2))}`。実時間に直すと `sin(ω/2) = ± sin(q₂/2)` で、格子の上でも厳密に線形の分散になる。
  - 第 1 成分から `z₃ = (1 ± (m/2) e^{−ia})/(1 ∓ (m/2) e^{ia})`、`a = (q₁+q₂)/2`。同論文の (6.20) の `tan(q_y/2)` の式と 10⁻¹⁵ で一致する(符号の対応も同じ)。
    このとき上の項の G(q) も 0 になる(bulk の方程式の、複素の運動量での解)。
  - 実の q₂ ごとに、2 つの符号の一方だけが |z₃| < 1 である(2 つの |z₃| の積は 1)。減衰するのは q₂ < q_c で +、q₂ > q_c で −、`q_c = −2 arccot(m/2)`(同 (6.21)、(6.22))。
    q_c は k > 0 で負、k < 0 で正なので、q₂ = 0 のまわりでは `z₁ = e^{2 sgn(k) asinh(sin(q₂/2))}`:**進む向きが k の符号で決まる、片方向だけのモード**である。
  - q₂ = 0 での z₃ は、上の項の ρ = (2 − |m|)/(2 + |m|) に等しい。エッジのモードが bulk にしみ込む深さは、bulk の軸方向の減衰と同じ因子で決まる。
  - 確かめていないこと:半空間の位置空間での運動方程式そのもの(このような解の重ね合わせが一般解であることは、同論文の付録 C に依っている)、
    時間と空間の格子間隔が違う場合(c ≠ 1)。

- **エッジのモードからの重力アノマリー**(v0.50.0。`ChernSimonsMaxwellEdgePhase`。`reference/csanomaly_reference.py` で確認。同論文の 6.2 節、(6.23)〜(6.31)):
  時間方向に T 個、境界に沿って L 個の site を持つ半空間で、時間方向の同一視を、境界に沿って δx だけずらす(同論文の Fig. 13)。
  エッジのモードが `Z_ねじれ² / Z_ねじれなし²` の位相に与える寄与は、q = 2πj/L についての
  `φ_T(q) = arg[(z_edge(q)^T − 1)/(z_edge(q)^T − e^{−iqδx})]` の和である(z_edge は上の項の z₁。同論文の (6.23) と 10⁻¹⁵ で一致。ここでの T は、同論文の β にあたる)。
  T が大きいと、φ は 0 と q_c の間(z_edge < 1 の側)で qδx、ほかで 0 に近く、q = 0 に折れ目、q_c に跳びができる。
  - 普遍的な項は、和のうち L に比例しない部分を、低温 T₁ ≫ L と高温 1 ≪ T₂ ≪ L で比べて取り出す(同 (6.7)、(6.31)):
    `Σ_q (φ_{T₁} − φ_{T₂}) = L ∫ dq/(2π) (φ_{T₁} − φ_{T₂}) + (1/12)(2π/L) δx sgn(k) + 補正`。
    `D = (和 − L × 積分) × L/(2πδx)` を計算すると、12 D は、k = 2、β = 0.5 で 1.00000(L = 128、T₁ = 10⁷、T₂ = 8)、0.99995(L = 256、T₂ = 16)、
    0.99999(L = 512、T₁ = 10⁸、T₂ = 16)。k = −2 では符号だけが逆になり、k = 3、β = 0.2 でも T₂ = 16 なら 0.99995〜0.99999。
    **分配関数そのものの位相では `A_IR = 2π sgn(k) δx/(24 L)`、カイラル中心電荷 sgn(k)** にあたる。
  - 補正:T₁ が有限だと、12 D は 1 から約 1.9 L/T₁ だけ小さくなる(L = 64、T₁ = 4000 で 0.970)。T₂ が小さすぎると、q_c での跳びが打ち消しきれない(k = 3、β = 0.2、T₂ = 8 で 1.003)。
  - **bulk のモードは効かない**(v0.51.0。`ChernSimonsMaxwellBulkRoot`。`reference/csbulkphase_reference.py` で確認):実の (q_x, q_y) では、G は z = e^{iq_τ} の関数として
    `G = c₀ − a z − ā/z`、`c₀ = 2 + λ(q_x) + λ(q_y) + m²/2`、`a = 1 − (m²/4) e^{i(q_x+q_y)}` で、つねに c₀ > 2|a| である。
    2 つの零点は `z₁ = 2ā/(c₀ + √(c₀² − 4|a|²))`(|z₁| < 1)と `1/z̄₁` で、|z| = 1 の上には来ない(gap がある。q = 0 では z₁ = ρ)。
    gap(−log|z₁| の最小)は、β = 0.5、k = 2 で 0.660(q = 0 でとり、−log ρ に等しい)、β = 0.2、k = 3 で 1.064(q = 0 以外でとる)。
    この対について、上の位相の式の積は `e^{iq_xδx} × (正の数)` になる。つまり **bulk の零点の対は、どの T でも厳密に q_xδx だけを与え、2 つの温度の比較には効かない**
    (乱数で選んだ運動量、T、δx で 10⁻¹⁶)。エッジのモードが違うのは、z が実で、相手になる零点を持たないからである。
  - **入っていないもの**:半空間で、どの実の q_y が現れるか(境界条件で決まる。上の主張は、実の q_y のひとつひとつについて成り立つ)と、
    同論文の (6.24) の符号 `(−1)^{n₀(L−1)δx}`(T によらない)。境界のない有限の格子での framing anomaly は、同論文も未解決としている。

- **Wilson loop と絡みの位相**(v0.45.0。`ChernSimonsMaxwellWilsonLoop`。`reference/cswilson_reference.py` で確認):整数の 2-cochain s について
  `⟨e^{i⟨s, F⟩}⟩ = exp(−(1/2) Jᵀ M⁺ J)`、`J = dᵀ s`(M⁺ は閉じた 1-cochain の補空間での逆)。運動量空間では、ゲージ変換の方向 g を足した
  `(M(q) + g g†)⁻¹` で計算する。2 つの loop については `⟨W₁W₂⟩/(⟨W₁⟩⟨W₂⟩) = exp(−J₁ᵀ M⁺ J₂)`。
  - **相互統計が出る条件**:`M = k((β/k) dᵀd − (i/4π) C)` なので、位相 × k は β/k だけの関数になる。
    20³ で、8×8 の loop と、それを貫く 10×8 の loop(辺どうしの距離 4。絡み数 1)について、位相 × k/2π は
    β/k = 0.05、0.1、0.25、0.75 に対し 1.013、0.9992、0.812、0.233(k = 2。k = 3 でも β/k = 0.1 なら同じ 0.9992)。
    32³ で距離を 7 にすると(14×14 と 16×14)、β/k = 0.05、0.1、0.25 に対し 0.99984、1.00000、0.970。
    つまり、loop が十分離れていれば位相は `2π/k × (絡み数)` になる。「十分」は 2 つの長さに対してである。
    - 連続理論の相関長 2πβ/k:補正はおおよそ `e^{−距離 k/(2πβ)}` のように減る(β/k = 0.25 で、距離 4 → 7 のとき 0.19 → 0.03)。
    - β/k を小さくすると伸びる、格子の長さ:Chern–Simons 核だけでは、`q₁ + q₂ + q₃ = π` の運動量で(ゲージ方向以外にも)零になり、
      そのモードに gap を与えるのは Maxwell 項だけである(20³ で 400 個の運動量。奇数の 21³ にはない)。
      零点があることは確かめた。同論文の 7.1 節は、この零モードの名残りとして、線に付く flux が対角方向に並ぶ符号の交代する管に分かれ、
      その重みが長さ k/(2πβ) で減ると述べている。補正の減り方は、v0.48.0 で、軸に沿った厳密な減衰の因子 ρ と比べた(上の「bulk のスペクトル」の項)。
    補正が最も小さいのは β/k = 0.1 の付近。貫かない loop(絡み数 0)では、位相は −0.016(k = 2、β = 0.2、20³)。
  - 確かめたこと:運動量空間の和が、位置空間で `(M + KKᵀ)x = J` を解いたものと一致すること(2×3×4、3×3×3。10⁻¹⁴)。
  - **1 本の loop の位相:spin と framing**(v0.46.0。`DisplacedLinkingNumber`。`reference/csspin_reference.py` で確認。同論文の 7.1 節):
    面 s の境界の曲線を σ/2(σ は ±1 の 3 つ組)だけずらしたものと、面 t の境界との絡み数を `Lk_σ(s, t)` と書く
    (`DisplacedLinkingNumber[s, t, sigma, dims]`)。σ = (1,1,1) では `Σ J∪t`、(−1,−1,−1) では `Σ t∪J`(J = dᵀs)で、cup 積の 2 つのずらし方にあたる。
    格子の曲線の接線は軸の方向だけなので、少しずらした自分自身との絡み数 `n_σ = Lk_σ(s, s)` は、ずらす向きの象限だけで決まる(σ と −σ は同じ値。4 つの数)。
    平面の曲線ではすべて 0 で、位相も 0 になる。
    - 離れた 2 つの loop の比の位相は、どの σ についても `−(2π/k) Lk_σ(s₁, s₂)`(上の 20³ の例では Lk_σ = −1)。
    - **n_σ がすべて同じ n で、曲線のどの部分も格子間隔の数倍あるとき、位相は `−(π/k) n`**。線の spin 1/(2k) であり、絡み数 1 あたり、相互の位相の半分になる。
      平面の 8 の字(辺 a の正方形 2 つ)の交点で、一方の線を高さ h、長さ 2w だけ持ち上げた曲線(w < a なら n_σ はすべて −1)について、
      位相 × k/π は β/k = 0.1 で 1.00002(28³、a = 8、h = 4、w = 4)、1.002(24³、a = 6、h = 3、w = 3)、0.983(24³、a = 6、h = 2、w = 2)。
      β/k = 0.25 では 28³ でも 0.843 で、絡みの場合と同じく、β/k = 0.1 の付近から離れると補正が大きい。
    - **n_σ が σ による曲線では、位相は `−(π/k) Σ w_σ n_σ` の形になる**。重み w は β/k だけの関数で、和は 1。
      辺の全体を持ち上げた曲線(w = a。n_σ は 4 つの対について 0、0、−1、−1)で、位相 × k/π は β/k = 0.03、0.05、0.1、0.16、0.25 に対し
      0.173、0.255、0.368、0.415、0.414(28³、a = 8、h = 4)。鏡像(x → −x。n_σ は 1、1、0、0)では −0.785、−0.742、−0.632、−0.572、−0.504 で、
      2 つの差は β/k = 0.1 で 0.99984(重みの和が 1)。h を 6 にしても、β/k ≤ 0.1 の値は 4×10⁻⁴ しか変わらない。
      β/k → 0 で重みは (1,1,1) の対に集まっていき(cup 積の点分離。Witten の framing。この例では 0。β/k = 0.03 ではまだ 0.173)、β/k が大きくなると 4 つの対に等しく分かれていく
      (Polyakov の幾何的な framing、writhe。この例では 0.5)。同論文の 7.1 節が述べる、2 つの framing の間の補間にあたる。
      「重み」という形は、上の 2 つの確認(鏡像との差が 1、h によらない)から読んだもので、導出はしていない。重みの値は、static な line の磁束を象限に分けたものとして測れる(v0.69.0。下の「決まっている量と決まっていない量」の項)。
      (v0.70.0 での訂正:この形は同論文の (7.7) にあり、重みは閉じた形で書ける。下の「framing の重みの式」の項。)
      β/k = 0.25 で 0.5 に届かないのは、相関長 2πβ/k が h に近づくためと考えている(h = 6 では 0.440)。
      (v0.69.0 での訂正:主な理由は、β/k = 0.25 では重みそのものが 0.457 で、0.5 でないことである。下の同じ項。)
    - `VillainFramedWilsonLoop`(arXiv:2303.06160。Maxwell 項なし)との関係:あちらでは線は双対格子の上にあり、電荷を対角方向に半分ずつ分けた点分離で、
      曲線を動かしたときの位相 `e^{−2πi q/(2k)}` は厳密に位相的である。ここでは線は格子の上にあり、同じ spin 1/(2k) が出るのは、上の条件を満たす曲線に限られる。
      同じ曲線についての 2 つの値を直接比べることは、していない(線の置き場所が違うので、対応づけが要る)。
  - **cup 積の規約を変える**(v0.47.0。`ChernSimonsMaxwellWilsonLoop[beta, k, s, sigma, dims]`。`reference/cscup_reference.py` で確認。同論文の 7.2 節の、一様な部分):
    σ の向きにずらした cup 積 `Σ ε_{μνρ} A_μ(x) F_{νρ}(x + (σ−1)/2 + e_μ)` を Chern–Simons 項に使う。σ = (1,1,1) がこれまでの cup 積。
    σ_μ = −1 の軸についての鏡映で移した cup 積に、向きを保つ符号を付けたもので、Leibniz 則を満たし、level は同じ k である。
    運動量空間では、核の cup 積の項 W に位相 `e^{i q·(σ−1)/2}` が掛かるだけになる。
    - 確かめたこと:`W† = e^{−i(q₁+q₂+q₃)} W`(`Σ A∪dB = Σ dA∪B`。ここから、σ と −σ が同じ理論であること、`q₁+q₂+q₃ = π` で W + W† が零になることが出る)。
      1 つの軸の鏡映 R と σ′ = R(1,1,1) について、cup 積 σ′ での曲線の値は、鏡映した曲線の、cup 積 (1,1,1) での値の複素共役に等しい(10⁻¹⁴。鏡映は level の符号を変える)。
    - n_σ が (0, 0, −1, −1) の曲線(28³)の位相 × k/π を、4 つの cup 積 (1,1,1)、(1,1,−1)、(1,−1,1)、(−1,1,1) で並べると、
      β/k = 0.03 で 0.173、0.173、0.785、0.785、β/k = 0.1 で 0.368、0.368、0.632、0.632。
      β/k を小さくすると、使った cup 積のずらし方での自己絡み数(0、0、−1、−1)に近づいていく(極限そのものは計算していない)。**同じ loop の位相が、cup 積の取り方で π/k(spin 1/(2k) の 2π 倍)だけ違いうる**、
      ということであり、n_σ がすべて同じ曲線では、4 つの cup 積で同じ値になる(β/k = 0.1 で 1.00002、1.00002、0.99893、0.99893)。
      上の「重み」の言い方では、cup 積 σ′ を使うと重みは σ′ の対に集まる。
    - していないこと:場所ごとに cup 積を変えたときの Wilson loop(線に沿って framing を回し、絡み数を 1 変える)。積の構成は次の項にある。
      並進対称性がなくなるので、運動量空間の計算は使えない。
  - **場所ごとに cup 積を変える**(v0.63.0。`InterpolatedCup`(3.8 節)。`reference/cupconvention_reference.py` で確認。同論文の 7.2 節、Fig. 21):
    同論文は、cube の 1 つの層の下では Fig. 2 の規約(ずれ `(x̂+ŷ+τ̂)/2`)、上ではずれが `(−x̂+ŷ+τ̂)/2` の規約(Fig. 21a)を使い、間の層の規則(Fig. 21b)を選べば Leibniz 則が保たれる、と述べる。
    - **一般論から先に出る層の規則**:3.8 節の `F = (1 − χ)∪ + χ∪′ + δχ∪H` で、χ を τ の階段関数にする。層の下ではもとの規約、上では回した規約そのもので、
      層の cube(角 o)の上では、もとの規約の 3 つの項に `A_x(o+τ̂)(dA)_{xy}(o+τ̂)` を足したものになる。
      これは、2 つの規約の間のホモトピー(x の向きの ∪₁)から出した式で、Fig. 21b を使っていない。
    - **Fig. 21b の規則**:図から、層の cube の上では、link (o; x) と面 (o+x̂; yτ)、(o+τ̂; xy)、link (o; y) と面 (o+ŷ; xτ)、link (o; τ) と面 (o−x̂+τ̂; xy) を掛ける、と読んだ(4 つの対)。
      符号は図から読まずに、4 つの係数を {1, 0, −1} の 81 通りに動かして `Σ (dφ∪dA) = 0`(ゲージ不変性)になるものを探すと、**(1, −1, 1, 1) の 1 通りだけ**が残る。
      図では、xy 面の上の 2 つの輪が同じ向きに描かれていて、後ろの 2 つの符号が等しいことと合う。
    - **2 つの比較**:層の cube の上で、Fig. 21b の規則は、F に `(dA)_{xτ}(o) B_{xy}(o+τ̂)` と、x の向きの差分(cube の上の和で消える)を足したものである。
      作用では、2 つは層の上の `Σ (dA)_{xτ}(o)(dA)_{xy}(o+τ̂)` だけ違う。これは場の強さだけで書けるゲージ不変な局所項である。
      **どちらも Leibniz 則を保つ層の規則であり、食い違いではない**。層の規則は一意ではなく、ホモトピーの取り方の分だけ自由度がある。
    - 同論文の「4 回繰り返して 1 回転させる」構成は、規約を 1 つずつ変える項を 4 つ足せばよい(参照実装で、それぞれに別の χ を使って Leibniz 則を確かめた)。
    - 成り立つ条件と、確かめていないこと:
      - Fig. 21b の読み方(どの link とどの面を掛けるか)は図からの読み取りで、本文に式はない。符号は図からではなく、ゲージ不変性から決めた。著者に確かめてはいない。
      - 確かめたのは、積と作用の代数的な性質(Leibniz 則、ゲージ不変性)だけである。規約を変えたときに anyon に付く磁束が回ること(Fig. 22)と、Wilson loop の位相が変わることは計算していない。
      - 2 つの層の規則で、磁束の回り方などが違うかどうかは、次の項(v0.68.0)。
  - **場所ごとに cup 積を変えたときの磁束と Wilson loop**(v0.68.0。新しい関数とテストはない。`reference/cslayer_reference.py` で確認。同論文の 7.2 節、Fig. 22):
    同論文は、τ に依る cup 積で、anyon に付いた磁束の profile が「τ が十分負では Fig. 18 のとおりで、τ が増えると反時計回りに回り、十分正では π/2 回っている。
    距離 r にある成分が回るのには r/c ほどの時間がかかる。同じ変更を 4 回繰り返すと 2π 回り、磁束の管と Wilson line の絡み数が 1 変わる」と述べる(数値で確かめた、とある。式と数値はない)。
    規約が τ だけに依るので、(q_x, q_y) ごとに、τ の位置と 3 つの向きを添字とする行列を解けばよい(Wilson loop は `exp(−½ Jᵀ M⁺ J)`)。
    層の規則は 2 通りで調べた:上の項の F(ホモトピーから作ったもの)と F′(Fig. 21b を読んだもの)。
    - **profile**:層の十分下では、static な line の隣の 4 つの面のうち対角の 2 つに、十分上では反対角の 2 つに、同じ値で多くの磁束がある(π/2 の回転)。同論文の最初の主張のとおり。
      大きい格子(下の「探索」)では、対角線の上に符号が交互の磁束が並ぶ(β/k = 0.03 で、近い方から 0.655、−0.316、0.151、−0.071)。
      line から j 列目の磁束が動く時刻は、層から測って、片側では j/2 ほど遅れ、反対側では j/2 ほど早い(「r/c ほどの時間」と合う)。
    - **磁束の保存から決まる量**:2 本の τ 方向の辺が層を 1 つまたぐ長方形の位相(× k/π)を、(y, τ) 面の長方形で y、(x, τ) 面の長方形で x と書く。
      `x − y = e` で、e は、規約が 1 つの理論での「対角の 2 つの象限の磁束 − 反対角の 2 つの象限の磁束」(全磁束を 1 とする)である。層の規則に依らない。
      対角の象限から出た磁束は、line を通る面 x = 一定 か y = 一定 のどちらかを横切るからである。e は β/k → 0 で大きくなる(β/k = 0.3、0.1、0.05、0.02 で 0.07、0.26、0.49、0.76)。
    - **規則に依る量**:x + y は F と F′ で違う。面 x = 一定 を横切る割合(対角線が反時計回りに回る向きの移動)を `u = −y/(x − y)` とすると、
      β/k = 0.3、0.1、0.05、0.03、0.02 で、F は 0.35、0.22、0.08、−0.06、−0.23、F′ は 0.35、0.27、0.21、0.14、0.03 である。
      正味の磁束の移動で見ると、反時計回りだけ(u = 1)でも時計回りだけ(u = 0)でもなく、規則と β/k に依る。
      profile の peak は対角から反対角へ移るが、それがどちら回りかは、peak の位置だけからは決まらない(向きのない直線が 90° 回るのは、+90° でも −90° でも同じである)。
    - **4 回の変更**(x、y、x、y の順に符号を変えて、もとの規約に戻る。どの層も F):4 つの層をまたぐ長方形の位相は、2 種類の長方形で同じで、層 1 つ分の 2(x + y) に等しい(層ごとの和)。
      順を逆(y、x、y、x)にすると、符号が変わる。枠が 1 回ねじれたときの値 ±2e(辺 1 本につき絡み数 1)にはならない:β/k = 0.3、0.1、0.05 で 0.04、0.30、0.81(2e は 0.13、0.53、0.98)。
      (v0.70.0 での訂正:「枠が 1 回ねじれたときの値(辺 1 本につき絡み数 1)」は、同論文の (7.7) の言葉では ±2 である。±2e は、対角と反対角の差の分だけが最短の向きに動くときの値で、これを 1 回のねじれと呼んだのは誤りだった。観測値はどちらでもない。下の「層をまたぐ位相を (7.7) の言葉で読み直す」の項。)
      層をまたぐ Wilson loop の位相は、絡み数の変化 1 にあたる値には量子化されず、層の規則に依る局所的な寄与を含む。
    - 成り立つ条件と、確かめていないこと:
      - 同論文との食い違いとしては扱わない。同論文が述べているのは磁束の profile と絡み数で、Wilson loop の位相の値は述べていない。profile についての主張(前後の形、時間の幅)は再現した。
        「反時計回り」と「絡み数が 1 変わる」を、正味の磁束の移動と Wilson loop の位相で測ると上のようになる、というのがここでの結果である。同論文の数値計算がどの量を見たのかは分からない。著者には確かめていない。
      - F′ は Fig. 21b の読み取りに依る。Fig. 21b は 1 つめの変更の図だけなので、4 回の変更は F でしか調べていない。
      - β/k ≤ 0.01 は、磁束の広がり(k/2πβ ほど)が格子に比べて大きく、調べられていない。β/k → 0 での u の極限は分からない。
        (v0.70.0:β/k = 1/64 まで調べた。下の「層をまたぐ位相を (7.7) の言葉で読み直す」の項。探索用のプログラムの解法の誤りも、そこに書いた。)
      - 大きい格子の数値(u の表、時刻、交互の符号、4 回の変更の β/k = 0.1 と 0.05)は、numpy を使う探索用のプログラムによる(24×24×32 から 56×56×64。2 つの大きさで 3 桁まで一致することは確かめた)。レポジトリには入っていない。
        `cslayer_reference.py` は、同じことを 12×12×16 と 12×12×24 の格子で、標準ライブラリだけで再現する(β/k = 0.3、0.2、0.1)。1 つの規約では `cscup_reference.py` の値と 10⁻¹⁵ で一致する。
      - Wolfram Language には、場所に依る cup 積での Gauss 積分の関数がまだない。テストもない。
      - 規約が (x, y) にも依る場合(1 本の line の枠だけを回す)は調べていない。
      - 結果と解釈は Claude によるもので、利用者による確認はまだ。
  - **場所ごとに cup 積を変えたとき、決まっている量と決まっていない量**(v0.69.0。新しい関数はない。`reference/csquadrant_reference.py` で確認。前の項の続き):
    - **場の強さの項としての書き直し**:v0.63.0 の式 `Σ F(A, dA) = Σ A∪dA + Σ χ H(dA, dA)` を、cube ごとの形で、すべての規約と方向について確かめた:
      `InterpolatedCup[χ, eps, mu](A, dA) = DisplacedCup[eps](A, dA) + d(χ H(A, dA)) + χ H(dA, dA)`(8 つの規約、3 つの方向、一般の χ と A)。
      H は、2 つの 2-cochain の上では 3-cochain で、規約 (1,1,1) の x の向きでは `H(F, G)(o) = F_{xτ}(o) G_{xy}(o+τ̂) − F_{xy}(o) G_{xτ}(o+ŷ)`、
      規約 (−1,1,1) の y の向き(4 回の変更の 2 つめ)では `F_{yτ}(o+x̂) G_{xy}(o+τ̂) − F_{xy}(o) G_{yτ}(o)` である。
      したがって、**cup 積を領域の中で変えた理論は、cup 積が 1 つの理論に、領域の中の場の強さの項 `−i(k/4π) Σ χ H(dA, dA)` を足したもの**である。規則 F では、領域の境界(層)に固有の項はない。
      F′(Fig. 21b の読み)は、H の 2 つの項のうち 1 つめを、cube 1 層分だけ下まで足したものにあたる。2 つの規則の違いは、この項を端のどこで切るかの違いである。
      `cslayer_reference.py` が使う項の表(1 つの slab、4 回の変更)が、この和と整数で一致することも確かめた(6³、乱数の A)。
      層をまたぐ Wilson loop の位相は、ゲージ不変な局所項への応答ということになる。前の項の「層の規則に依る局所的な寄与」は、この項の端の取り方の違いである。
    - **e は、規約が 1 つの理論だけで決まる**:static な line の磁束を、line のまわりの 4 つの象限に分けて、運動量空間で求めた(28×28×2、象限は 6×6 面、β/k = 0.1)。
      対角の 2 つの象限は 0.316209 ずつ、反対角の 2 つは 0.183790 ずつで、和は 0.999997。規約 (−1,1,1) では 2 種類が入れ替わる。
      `e = 0.264839` で、層をまたぐ長方形の `x − y` は、16×16×24 の格子で 0.264835(F)、0.264826(F′)。前の項で 3 桁だった一致が、4〜5 桁になった。
      β/k = 0.2 では e = 0.11547(56×56×2、象限は 13×13 面)、x − y = 0.11553(24×24×32、F)。
    - **framing の重みは、象限の磁束と一致する**:v0.46.0 の「重み」(上の「1 本の loop の位相:spin と framing」の項。数値から読んだもの)のうち、cup 積のずれの対でない 2 つの対の重みの和は、反対角の 2 つの象限の磁束に等しい。
      自己絡み数が 0、0、−1、−1 の曲線の位相 × k/π は 0.368039(28³、辺 8、高さ 4)、反対角の磁束は 0.367579。差 4.6×10⁻⁴ は、曲線が有限であることによると考えている。
      β/k = 0.03、0.05、0.16 でも、曲線の値 0.173、0.255、0.415 に対して、磁束は 0.1727、0.2552、0.4231。
      規約 (1,1,1) の理論は 3 つの軸の巡回で変わらないので、ほかの 3 つの対の重みは等しく、4 つの重みは `(1 + 3e)/4`、`(1 − e)/4`、`(1 − e)/4`、`(1 − e)/4` である(β/k = 0.1 で 0.4486 と 0.1838)。
      β/k = 0.2、0.25、0.3、0.5 での反対角の磁束は 0.4423、0.4572、0.4668、0.484。**β/k = 0.25 の曲線の値が 0.5 に届かない主な理由は、曲線の大きさではなく、重みそのものがまだ 0.5 でないこと**である
      (上の項の説明の訂正。曲線の値 0.414、h = 6 での 0.440 は、0.4572 に近づく途中にあたると考えている)。4 つの重みが 1/4 ずつになるのは β/k → ∞ で、近づき方は遅い(下)。
      「重みつき平均」という形そのものの導出は、まだない。
    - **質量が小さいときの分かれ方**(探索用のプログラム。64×64×96 まで):格子の単位での質量を m = k/(2πβ) とする。β/k = 0.3、0.5、0.7、1.0 で、
      u は F で 0.343、0.377、0.396、0.410、F′ で 0.348、0.379、0.397(1.0 は計算していない)。`(x + y)/m²` は F で 0.074、0.076、0.075、0.075、F′ で 0.072、0.075、0.074。
      `e/m²` は 0.236、0.309、0.360、0.415 で、`e/m² − log(1/m)/(2π)` は 0.135、0.126、0.124、0.122 とほぼ一定である。
      **x + y は 2 つの規則で同じ値(0.075 m² ほど)に近づき、e は log の分だけ大きい(m² (log(1/m) + 0.8)/(2π) ほど)**ので、u は 1/2 にゆっくり近づく。
      質量が小さいと、対角の象限から出た磁束は、line を通る 2 つの面をほぼ半分ずつ横切る。和 x + y は差 e に比べて小さくなる(β/k = 1 で 0.18 倍)。
    - 成り立つ条件と、確かめていないこと:
      - 書き直しは代数的な恒等式で、厳密である。「位相的な量である理由がない」は、そこからの解釈で、位相的な値が出ないことの証明ではない(出ないことは、前の項の数値による)。
      - 0.075 という数と log の形は、4 つの β/k の値から読んだもので、導出はしていない。格子の大きさによる変化は 2〜4%(β/k = 0.3、0.5、1.0 を 2 つの大きさで比べた)。この数値は、レポジトリにない探索用のプログラムによる。
        `csquadrant_reference.py` は、16×16×24 の格子で、β/k = 0.1、0.2、0.3 について、u が β/k とともに増え、2 つの規則の差が縮むことだけを確かめる。
      - 重みと象限の磁束の一致は、β/k = 0.03、0.05、0.1 で 3 桁まで(0.16 では、曲線の値が 2% 小さい。相関長が曲線の大きさに近づくためと考えている)。重みが磁束に等しいことの導出は、していない。
        (v0.70.0:重みつき平均の形、重みが象限の磁束に等しいこと、e の log の形と定数は、次の項で導いた。x + y の 0.075 m² は導いていない。v0.74.0:ゆっくり変える極限の x + y は、小さい m で m²/(4π) = 0.0796 m²。層 1 つの値は計算し直していない。v0.75.0:層 1 つの値も、無限に大きい格子では同じ極限に近づく(β/k = 2 で 0.0793 m²)。0.075 は格子の大きさの効果だった。)
      - 同論文との食い違いとしては扱わない(前の項と同じ)。著者には確かめていない。
      - 規約が (x, y) にも依る場合は、書き直しでは χ を取り替えるだけだが、その Gauss 積分はしていない。Wolfram Language には、場所に依る cup 積での Gauss 積分の関数がまだない。
      - 結果と解釈は Claude によるもので、利用者による確認はまだ。
  - **framing の重みの式**(v0.70.0。`ChernSimonsMaxwellFramingWeights`。`reference/csframing_reference.py` で確認。同論文の 7.1 節、(7.6)、(7.7)):
    同論文は、Wilson loop に付く磁束の実部を、双対格子の上の磁束の管の和 `Re(dA_cl) = (−2πQ/k) Σ_a λ_a σ^a`(Σ λ_a = 1)と書き、loop の位相を `−(πQ²/k) Σ_a λ_a link(γ̃_a, γ)` と書く((7.6)、(7.7))。
    重み λ_a については、減衰の長さと、符号が交互になることを述べていて、式はない(全文を検索した)。
    **v0.46.0 の「重みつき平均」(上の「1 本の loop の位相:spin と framing」の項)は、この (7.7) である。v0.46.0 と v0.69.0 では「数値から読んだもので、導出はない」と書いたが、形は同論文にあった(見落としの訂正)。**
    ここでは重みを閉じた形で与え、(7.7) を有限の格子の上の恒等式として確かめた。
    - **恒等式**:m = k/(2πβ)、`G(q) = λ(q) + m²(1 + cos(q·σ))/2`(σ は cup 積のずれ。σ = (1,1,1) なら `ChernSimonsMaxwellInversePropagator`)、
      `w(x) = m² (1/V) Σ_q cos(q·x)/G(q)`、`wt(u) = (w(u + (1−σ)/2) + w(u + (1+σ)/2))/2` とする。
      面 s の境界を u + (1/2,1/2,1/2) だけずらした曲線と、境界そのものとの絡み数を L(u) と書く(`DisplacedLinkingNumber[s, t, dims]` で、t は s を −u だけ平行移動した面)。
      **`Im log⟨W(s)⟩ = −(π/k) Σ_u wt(u) L(u)`** が、どの面 s、どの β、k、σ でも、周期的な格子の上で厳密に成り立つ。重みの和は 1 である。
      `ChernSimonsMaxwellFramingWeights[beta, k, sigma, dims]` は wt の配列を返す(位置 u + 1 の成分が wt(u))。
      確認:4×4×6 と 4×5×4 の格子の、平らでない面で、両辺が 10⁻¹⁵ で一致(σ = (1,1,1)、(−1,1,1)、(1,−1,−1)。β/k = 0.05、0.1、0.12)。平らな面では L(u) がすべて 0 で、位相も 0。
      乱数の面でも確かめた(位置空間の行列をそのまま解く別の計算。10⁻¹⁴。レポジトリにはない)。
    - **導出**(Claude による):cup 積のずれが σ の行列を K とすると、Kᵀ はずれが −σ の行列である。ゲージの方向に直交する平面の上で `K + Kᵀ = 2√λ cos(q·σ/2) R`、R² = 1 となるので、
      `M = β dᵀd − i(k/4π)(K + Kᵀ)` の逆のうち、k について奇の部分は `i m (K + Kᵀ)/(2βλG)` である。
      `Jᵀ K J′/λ` の q についての和は、一方を σ/2 ずらした 2 つの曲線の絡み数で、`1/G` は w/m² の Fourier 変換である。Kᵀ の項は −σ/2 のずれを与え、2 つの平均が wt になる。
    - **octant ごとの和が、v0.46.0 の重みである**:曲線の各部分が重みの届く範囲より長ければ、L(u) は u + (1/2,1/2,1/2) の octant だけで決まり(n_σ。反対の octant は同じ値)、位相は `−(π/k) Σ W n` になる。
      W は wt の octant ごとの和である。24³、β/k = 0.1 で、cup 積のずれの対は 0.448630、ほかの 3 つの対は 0.183790 ずつ。
      v0.69.0 の e = 0.264839 からの予想 (1 + 3e)/4 = 0.448629、(1 − e)/4 = 0.183790 のとおりである。σ = (−1,1,1) では、大きい重みがその対に移る。
      τ について和を取ると static な line の象限ごとの磁束になる(0.316210 と 0.183790。v0.69.0 の値は 0.316209 と 0.183790)。
      **v0.69.0 で「導出はしていない」と書いた、重みと象限の磁束の一致は、この式から出る。**
      xy 面の対角線から外れた 2 つの対の重みは、β/k = 0.03、0.05、0.1、0.16、0.25、0.5、1.0 で 0.1727、0.2552、0.3676、0.4232、0.4573、0.4844、0.4948
      (v0.46.0 の曲線の値は 0.173、0.255、0.368、0.415、0.414。β/k ≥ 0.16 では、曲線が重みの届く範囲に比べて小さい)。
    - **質量が小さいときの e**:`e = (xy 面の対角の 2 つの対の重み) − (ほかの 2 つの対の重み)` は、m が小さいとき `m² (log(1/m) + (5/2) log 2 − 1)/(2π)` に近づく((5/2) log 2 − 1 = 0.7329)。
      `2πe/m² − log(1/m)` は β/k = 1、2、4 で 0.7529、0.7395、0.7349(探索用の計算では β/k = 8 で 0.7335)。v0.69.0 で「0.8 ほど」と読んだ定数である。
      理由:座標ごとに偶の関数では、象限の符号をつけた和は原点の値だけになり(差分の和が端の項だけを残す)、それは m² × 格子の Green 関数の原点の値 `(log(1/m) + (5/2) log 2)/(2π)` である。
      1/G のうち q_x と q_y の両方について奇の部分が、最低次で −m²/(2π) を与える。この最低次の評価は概算で、証明ではない。
    - 成り立つ条件と、確かめていないこと:
      - 恒等式は Gauss 積分の書き直しで、内容は同論文の (7.7) と同じである。ここで加えたのは、重みの具体的な形と、有限の格子での厳密な確認だけである。
      - octant ごとの和への置き換えは、曲線の各部分が重みの届く範囲より長いときだけ成り立つ。β/k が小さいと、重みは符号を交互に変えながら、cup 積のずれの方向に m/4 ほどの長さまで届く(`ChernSimonsMaxwellDecayFactor`)。
      - octant は、格子を各方向で半分に分けて定める(u の成分が 0 から L/2 − 1 までを正とする)。関数は配列を返すだけで、和は利用者が取る。格子の大きさが奇数のときの分け方は決めていない。
      - 導出は Claude によるもので、利用者による確認はまだ。
  - **層をまたぐ位相を (7.7) の言葉で読み直す(v0.68.0 の訂正を含む)**(v0.70.0。新しい関数とテストはない。`reference/cstwist_reference.py` で確認。同論文の 7.2 節):
    (7.7) では、位相は `−(π/k) Σ_a λ_a link(γ̃_a, γ)` である。同論文の 7.2 節は、cup 積を 4 回変えると磁束の管が line を 1 回まわり、管と line の絡み数が 1 変わる、と述べる。
    v0.68.0 の記号(層を 1 つまたぐ長方形の位相 × k/π が、(y, τ) 面で y、(x, τ) 面で x。x − y = e)で言うと、次のようになる。
    - **比べる値**:すべての磁束の管が、2 本の辺のそれぞれのまわりを同じ向きに 4 分の 1 回ると、象限 1 つ分の磁束が、line を通る半平面を横切る。そのとき `x + y = ±1` である
      (`y = −(1 + e)/2`、`x = −(1 − e)/2`、または `y = (1 − e)/2`、`x = (1 + e)/2`)。4 回の変更では `2(x + y) = ±2` で、辺 1 本につき絡み数 1 にあたる。
      対角と反対角の差 e の分だけが最短の向きに動くなら、`x + y = ±e`、4 回で ±2e である。
      **v0.68.0 では ±2e を「枠が 1 回ねじれたときの値」と書いたが、同論文の言う値は ±2 である(訂正。README と `cslayer_reference.py` の文も直した)。観測される値は、どちらでもない。**
    - **層 1 つの x + y**(標準ライブラリの解法。24×24×32 から 32×32×64):β/k = 0.1、0.05、0.03、0.02、1/64 で、F は 0.150、0.407、0.731、1.107、1.415、F′ は 0.124、0.282、0.466、0.719、0.959。
      β/k が小さくなると大きくなり、F は β/k = 0.02 で 1 を超える。1 で止まらない。
      β/k = 1/64 は、同論文の Fig. 18(b)(e² = 64、k = −1)の値である。そこでは、F′(Fig. 21b の読み)の値が 0.96 で、4 分の 1 回転の値 1 に近い。F は 1.41。
      48×48×96 の格子(長方形 22×48)でも、F は 1.414、F′ は 0.958 で、x − y は 0.80857 と 0.80856(e = 0.80863)。
      F′ が β/k < 1/64 で 1 を超えるかどうかは、計算していない。(v0.71.0:超える。次の項。)
    - **4 回の変更**(F。24×24×48、長方形 10×40):β/k = 0.3、0.1、0.05 で 0.040、0.300、0.813(v0.68.0 と同じ値)。±2 でも ±2e でもない(2e は 0.13、0.53、0.98)。
    - **探索用のプログラムの解法の誤り**:探索用のプログラム(numpy)は、(q_x, q_y) ごとの行列を、部分ピボットの Gauss 消去(`numpy.linalg.solve`)で解いていた。
      τ 方向に長い格子では、行列の条件数が小さい(30 ほど)のに、精度を失う。規約が 1 つの平らな長方形(位相は 0 のはず)で、運動量ごとに 3×3 の行列を解いた値との差が、
      16×16×64 で 10⁻⁸、16×16×96 で 10⁻³、16×16×128 で 0.1 だった。QR 分解で解くと 10⁻¹⁵ で合う。
      `cslayer_reference.py` の消去(標準ライブラリ)は、8×8×64 でも 10⁻¹⁵ の精度がある(`cstwist_reference.py` の 3)。
      v0.68.0 と v0.69.0 に書いた探索の数値(u の表、4 回の変更、質量が小さいときの表)は、格子が τ 方向に 64 以下だったので(β/k = 1.0 だけ 96)、誤差は小さかった:標準ライブラリの解法で計算し直して、書いた桁まで同じ値になった(層 1 つは β/k = 0.02 から 1.0 までの 8 点、4 回の変更は 3 点。格子は同じか、近い大きさ)。誤りが目に見えたのは、今回 τ 方向に 96 の格子で β/k ≤ 0.03 を計算したときである(β/k = 1/64 で x が −155 になった)。v0.69.0 で計算していなかった β/k = 1.0 の F′ は、u = 0.410、(x + y)/m² = 0.0745。
    - 成り立つ条件と、確かめていないこと:
      - 同論文との食い違いとしては扱わない。同論文が「数値で確かめられる」と書いているのは磁束の profile の回転で、絡み数の変化はそこからの結論として書かれている。Wilson loop の位相の値は書かれていない。
        β/k = 1/64 で F′ の値が 1 に近いことが、同論文の主張とどう関係するのかは分からない。著者には確かめていない。(v0.71.0:β/k をさらに小さくすると 1 を通り過ぎるので、1/64 での値は途中の値である。)
      - F′ は Fig. 21b の読み取りに依る(v0.63.0)。Fig. 21b は 1 つめの変更の図だけなので、4 回の変更は F でしか調べていない。
      - 「4 分の 1 回転で ±1」は、象限ごとの磁束の保存から出る値で、管ごとの動きは見ていない。(v0.71.0:半平面を横切る磁束を、距離ごとに見た。次の項。)
      - 結果と解釈は Claude によるもので、利用者による確認はまだ。
  - **層をまたぐ磁束はどこを通るか。β/k < 1/64。cup 積をゆっくり変える場合**(v0.71.0。新しい関数とテストはない。`reference/csflow_reference.py`、`reference/csramp_reference.py`、`reference/cstwist_reference.py` で確認。同論文の 7.2 節、Fig. 18(b)、Fig. 22):
    前の 3 つの項の続き。記号は同じ(層を 1 つまたぐ長方形の位相 × k/π が、(y, τ) 面で y、(x, τ) 面で x。x − y = e)。規則 F はホモトピーから作ったもの、F′ は Fig. 21b の読み。
    - **β/k < 1/64 での x + y**(標準ライブラリの解法。64×64×128、長方形 30×64。48×48×96 との差は 4×10⁻³ 以下):β/k = 1/80、1/100、1/125 で、F は 1.762、2.196、2.738、F′ は 1.251、1.638、2.141。
      **F′ も 1 を超える。β/k = 1/64 での 0.96 は、途中の値である。** どちらの規則も、ほぼ k/β に比例して大きくなる(m = k/(2πβ) で割ると、1/64 から 1/125 で、F は 0.139 から 0.138、F′ は 0.094 から 0.108)。(v0.75.0:大きい m での係数は、2 つの規則とも 0.136688。)
      計算の前の予想(F′ は 1/80 で 1.2、1/100 で 1.6 ほど、F は 1.77 と 2.2)のとおりだった。`cstwist_reference.py` は、1/80 を 32×32×64 で再現する(1.766 と 1.255)。
    - **位相は、line を通る半平面を横切る磁束の 2 倍**(`csflow_reference.py` の 1。計算の前に書いた):static な line 1 本が (x₀, y₀) にあるとする。line を通る 4 つの半平面 E(y = y₀、x > x₀)、N(x = x₀、y > y₀)、W、S を横切る磁束(dA^cl の実部。line の全磁束を 1 とする)を、τ について足したものを c_E、c_N、c_W、c_S とする。
      向きは E → N → W → S を正にとる(cup 積のずれが (1, 1) から (−1, 1) へ回る向き)。このとき
      `x = −2 c_E`、`y = −2 c_N`、`c_E = c_W`、`c_N = c_S`、`c_N − c_E = e/2`。したがって `x + y = −(4 c_E + e)`。
      場から求めた c と、長方形の位相から求めた x、y を比べた。β/k = 0.1(24×24×32)で、−2c_E は 0.2075(F)、0.1946(F′)、x は 0.2075、0.1946。β/k = 1/64(32×32×64)で、−2c_E は 1.1113、0.8831、x は 1.1113、0.8831。
      −2c_N と y は、β/k = 0.1 で 4 桁、1/64 で 0.012 まで合う(N を横切る磁束は距離ごとに符号が交代し、距離 8 までの和では収束が遅い)。
    - **磁束の並び**(同 2。β/k = 1/64):層のずっと下では、対角の上の plaquette に、符号が交代する磁束がある。line から外へ 0.81、−0.55、0.37、−0.25、0.17、…(同論文の Fig. 18(b) と同じ形)。ずっと上では、同じ値が反対角の上にある。
      対角の 2 本の腕を NE、SW、反対角の 2 本を NW、SE と呼ぶ。腕の上で、line から r 番めの plaquette を「距離 r の管」と呼ぶ。
    - **時間の順序**(同 3):腕 SW は層の前に終わる。距離 r の管は、層のすぐ下の面から数えて r 面前に終わる。腕 NW は層の後に始まる。距離 r の管は、層のすぐ上の面から数えて、F では r + 1 面後、F′ では r 面後に始まる(管の磁束が、ずっと下での値の半分を超える面で測った。r ≤ 5)。
      腕 NE が終わるのと、腕 SE が始まるのは、層のところで、どの距離でも 1 面以内である。
      同論文の「距離 r の磁束成分の回転には、r/c ほどの時間がかかる」と合う。
    - **半平面を横切る場所**(同 4):E を横切る磁束は、line のすぐ隣にある。c_E の 0.97 以上が、line から格子 2 つ分以内である(F:距離 0、1 で −0.414、−0.132。F′:−0.243、−0.187。その先は、どちらも大きさ 0.007 以下)。
      N を横切る磁束は、距離 d ≥ 1 で、腕 NE の管 (d, d) と同じ符号(NE → NW の向き)を持ち、大きさはその 0.2〜0.35 倍である(2 ≤ d ≤ 6)。符号が交代するので、和ではほとんど打ち消す。
    - **剛体の管との比較**(同 5):すべての管が、その磁束を NE から NW へ、SW から SE へ運ぶなら、c_N = (1 + e)/4、c_E = (1 − e)/4 で、x + y = −1 になる。
      計算では、β/k = 1/64 で、c_N は −0.15(F)、−0.04(F′)、c_E は −0.56、−0.44、x + y は +1.41、+0.96 である。
      象限を移る磁束の大部分は、line のすぐ隣で、E と W を逆の向きに横切る。その量は層の規則に依る。
      **profile の見え方(腕が入れ替わること、かかる時間が r に比例すること)は同論文の記述と合う。しかし、半平面を横切る磁束、つまり位相は、管が剛体として回るときの値にならない。符号も逆である。**
    - **cup 積をゆっくり変える**(`csramp_reference.py`):`InterpolatedCup[χ, eps, mu]` は、0 と 1 以外の χ でも Leibniz 則を満たす(v0.63.0)。χ を、τ について T 層かけて、0 から 1 まで直線で上げる。T = 1 が、これまでの層 1 つである。
      F′ にあたる規則は、χ が上がる層のそれぞれに、(dχ) × (Fig. 21b の項 `(dA)_xτ(o) (dA)_xy(o + τ̂)`) を足したものとする。
      - 核が d(λ) の上で消えること(ゲージ不変性)は、T = 1、3、8 と 2 つの規則で 10⁻¹⁵。T = 1 は `cslayer_reference.py` の値と一致する。x − y = e は、どの T でも成り立つ。
      - **T を大きくすると、2 つの規則の x + y は同じ値に近づく**(計算の前の予想のとおり。速さは、予想の 1/T より速く、1/T²)。差は、β/k = 0.1 で T = 1、2、4、8、16 について 0.0258、0.0106、0.0030、0.0008、0.0002、β/k = 0.05 で T = 1、4、8、16 について 0.125、0.021、0.006、0.0016。
        F′ と F の差の項は dχ の 1 次で、(dA)_xτ の実部(移動中の磁束)も dχ の 1 次なので、少なくとも 1/T では小さくなる。
      - **共通の値**(32×32×64、長方形 14×44。β/k = 0.02 は 32×32×96、長方形 14×72):

        | β/k | 0.3 | 0.1 | 0.05 | 0.03 | 0.02 |
        |---|---|---|---|---|---|
        | e | 0.066 | 0.265 | 0.490 | 0.655 | 0.759 |
        | 層 1 つ、F | 0.0209 | 0.150 | 0.407 | 0.731 | 1.108 |
        | 層 1 つ、F′ | 0.0201 | 0.124 | 0.282 | 0.466 | 0.719 |
        | T = 16、F | 0.0209 | 0.160 | 0.520 | 1.132 | 1.972 |
        | T = 16、F′ | 0.0209 | 0.160 | 0.518 | 1.125 | 1.950 |

        β/k = 0.02 の T = 32 は、1.990 と 1.984。1/T² の形で外挿すると、β/k = 0.1、0.05、0.03、0.02 で 0.160、0.521、1.14、2.00(2 つの規則の差は 2×10⁻³ 以下)。
        1 でも e でもない。層 1 つの値より大きく、β/k が小さくなると大きくなる。β/k = 0.02 での 2.00 は途中の値である(0.03 から 0.02 の間で、m が 1 増えるごとに 0.32 増えている)。
        計算の前の予想(β/k = 0.03 で 0.8 ほど)は外れた。
      - つまり、層の規則(層の上の局所的な項)に依らない量が、ゆっくり変える極限にある。それも、絡み数にあたる値にはならない。
    - 成り立つ条件と、確かめていないこと:
      - 同論文の 7.2 節の主張(cup 積を 4 回変えると、管と line の絡み数が 1 変わる)にあたる位相は、層 1 つの 2 つの規則でも、ゆっくり変える場合でも、出てこない。同論文は位相の値を書いていない。著者には確かめていない。食い違いとしては、まだ扱わない。
      - 「管」は、磁束の場の値から読んだものである。Gauss 積分の磁束は連続な場で、管 1 本ずつを追う定義があるわけではない。
      - 同論文の Fig. 22 と、移動中の磁束の位置を細かく比べることは、していない。
      - ゆっくり変える場合の 4 回の変更は、計算していない。ゆっくり変える極限の値の式は、導いていない。χ を直線以外の形で上げた場合も、見ていない。(v0.73.0:式と、直線以外の形は、2 つ後の項。)
      - 探索では numpy で場を見た。ここに書いた数値のうち、参照実装が再現するのは、β/k = 0.1、0.05、1/64、1/80 のものである(表のほかの値は、同じ関数で、より大きい格子)。
      - 結果と解釈は Claude によるもので、利用者による確認はまだ。
  - **場所に依る cup 積の Gauss 積分を、位置空間で**(v0.72.0。`ChernSimonsMaxwellKernel`、`ChernSimonsMaxwellWilsonLoop[beta, k, s, product, dims]`。`reference/csposition_reference.py` で確認。同論文の 7.2 節):
    cup 積が場所に依る場合の Gauss 積分は、これまで Python の参照実装にしかなかった(v0.68.0〜v0.71.0)。Wolfram Language の関数にした。
    - **積そのものから核を作る**:1-cochain A の link ごとに記号の変数を 1 つ置き、`Σ product[A, dA]` を、その変数の 2 次式として評価する。K + Kᵀ は、その 2 階微分の行列である(`CoefficientArrays`)。d の行列と、0-cochain の coboundary の行列も、同じ方法で読み取る。
      `product` は、`Cup`、`DisplacedCup[eps]`、`InterpolatedCup[chi, eps, mu]`、純関数のどれでもよい。積の式を別の場所に書き写さないので、Lattice の層の定義がそのまま使われる。χ は 3 つの座標のどれに依ってもよい。
      `ChernSimonsMaxwellKernel[beta, k, product, dims]` は `M = β dᵀd − (ik/4π)(K + Kᵀ)` の疎行列を返す。行と列は link で、方向 1 の link(base point は辞書式の順)、方向 2、方向 3 の順に並ぶ。β と k が厳密なら成分も厳密で、`4πi × ChernSimonsMaxwellKernel[0, 1, product, dims]` が K + Kᵀ(整数)。
    - **Wilson loop**:M は、閉じた 1-cochain(ゲージ変換 dλ と、3 つの定数)の上で消える。`(M + G Gᵀ + N Nᵀ) x = J` を解いて `exp(−Jᵀx/2)` を返す(G は 0-cochain の coboundary、N の列は 3 つの定数)。J = dᵀs は閉じた cochain と直交するので、足した項は解を変えない。β > 0 が要る。
      運動量空間の形 `ChernSimonsMaxwellWilsonLoop[beta, k, s, sigma, dims]` と同じ量である(`product` が符号の list でないときに、この形が使われる)。
    - **確かめたこと**:
      - 整数で厳密(3×3×4。テスト `Villain-chern-simons-maxwell-kernel`):K + Kᵀ は対称で、dλ と定数の上で消える(cup 積が 1 つの場合と、3 つの座標すべてに依る χ での `InterpolatedCup`)。dᵀd も同じ。
        χ のあるところで規約を変えると、`χ H(dA, dA)` の行列が足される(v0.69.0 の恒等式を格子の上で足した形。χ が x、y にも依る場合を含む)。積から H の項を除くと、dλ の上で消えない(成分の最大は 6)。成分の絶対値の和(864、1112、1112)は参照実装と同じ。
      - 浮動小数点(テスト `Villain-chern-simons-maxwell-position-space`。β = 0.2、k = 2):cup 積が 1 つのとき(4×4×6、3 つの σ)、運動量空間の関数の値と 10⁻¹⁰ で比べる。χ が τ の階段のとき(4×4×8)と、2 層かけて上げるときは、参照実装の値と 10⁻⁹ で比べる。
        参照実装(位置空間、同じ解き方)は、この 3 つの場合に、運動量空間の参照実装(`cscup_reference.py`、`cslayer_reference.py`、`csramp_reference.py`)と 10⁻¹⁴ で合う。
      - **χ が 3 つの座標すべてに依る場合**:2×2×2 個の site の箱の上で χ = 1 とし、そこで方向 3 の符号を変える(4×4×8、β/k = 0.1)。箱のところを通る 2×4 の長方形の位相(Im log W。ラジアン、k = 2)は、(y, τ) 面で +0.344、(x, τ) 面で −0.344(cup 積が 1 つなら 0)。
        こういう配置は、χ が τ だけに依ると仮定するこれまでの参照実装では計算できなかった。
    - 成り立つ条件と、確かめていないこと:
      - **小さい格子用である。** 変数は link の数(3V)だけあり、行列を密にして解く。4×4×8(384 変数)は問題ない。大きい格子には、τ ごとの行列を使う参照実装(`cslayer_reference.py`)のほうがよい。
      - χ が 3 つの座標に依る場合の値は、Wolfram Language と Python の、同じ解き方の 2 つの計算を比べるだけで、別の方法による計算はない。厳密に確かめてあるのは、ゲージ不変性と `χ H(dA, dA)` の恒等式である。
      - Fig. 21b の読みの規則 F′ は、積の形では書いていない(作用に足す項として読んだだけである)。
      - 箱の例は、計算できることを示すためのもので、位相の値の意味は調べていない。
      - 新しい関数とテストは、Wolfram の kernel のない環境で書いた。利用者の環境での実行の記録は 9 節。
  - **cup 積をゆっくり変えたときの位相を、式で**(v0.73.0。新しい関数とテストはない。`reference/csadiabatic_reference.py`。同論文の 7.2 節):
    v0.71.0 では、χ を T 層かけて上げると、層の 2 つの規則の x + y が同じ値に近づくことを、数値で見た。その値を、χ が一定の理論だけから求める式を導いた。
    - **記号**:χ は τ だけに依る。運動量 (q_x, q_y) ごとに、
      `M_χ(ω)` は、χ が一定の理論の核(ゲージの項を含む。3×3)を、τ 方向の平面波 e^{iωτ} の上で見たもの。`G_χ(ω)` はその逆行列。
      `P(ω′, ω″)` は、立方体の層 1 つで χ を 1 上げたときの核の変化を、振動数 ω″ の平面波から ω′ の平面波への成分で見たもの(3×3)。核は χ(τ) の 1 次式なので、どの層でも同じ形で、`P(ω, ω) = ∂M_χ/∂χ` である。
    - **式**:静的な source J(τ 方向の line)の場は、χ がゆっくり変わるとき
      `A(τ) = a_χ + (dχ/dτ) b_χ + …`、`a_χ = i G_χ(0) J`、`b_χ = i ∂_ω[G_χ(ω) P(ω, 0)] a_χ`(ω = 0、χ = χ(τ))。
      第 1 項は、その τ での χ の理論の静的な場である。第 2 項が、移動中の場である(χ の小さい変化 δχ への 1 次の応答 `δA(ν) = −G_χ(ν) δχ(ν) P(ν, 0) a_χ` を、振動数 ν の 1 次まで展開したもの。0 次は a_χ の χ による変化である)。
      τ 方向の 2 辺が長い長方形(幅 w)が、χ が 0 から 1 に上がる層を通るとき、
      `Im log W = ∫₀¹ Φ(χ) dχ + E(σ′) − E(σ)`、
      `Φ(χ) = −(1/2) Σ_q [(2 − 2 cos(q w))/(L_x L_y)] Re{[∂_ω(G_χ(ω) P(ω, 0)) G_χ(0)]_ττ}`(ω = 0。和は (q_x, q_y) について。cos の中の q は、(x, τ) 面の長方形では q_x、(y, τ) 面では q_y)。
      E(σ) は、cup 積が σ 1 つの理論で、平らな長方形の位相のうち、上半分の link から来る分である。χ が一定の理論では、平らな長方形の位相は 0 である(χ = 0.3、0.7 で 10⁻¹⁶)。それで、長い辺からは dχ/dτ の項だけが残る。
      式には、χ の上げ方(速さと形)が入らない。層の規則も入らない(F′ の項は dχ を含み、そのうち位相に入る部分は、静的な場では消えるので、dχ/dτ の 1 次である)。
    - **端は x + y から落ちる**:`E_x(σ′) = −E_x(σ) = E_y(σ) = −E_y(σ′)`(10⁻⁸。x の鏡映は σ を σ′ に、k を −k に移す。x と y の入れ替えは σ を変えずに、k を −k に移す)。よって

      **`x + y = (k/π) ∫₀¹ (Φ_x + Φ_y) dχ`**。

      端は、x − y = e のほうに要る。Φ_x と Φ_y は、χ と 1 − χ で同じ値である。
    - **確かめたこと**(`csadiabatic_reference.py`。標準ライブラリ。∂_ω は幅 10⁻⁵ の中心差分、χ の積分は 12 点の Gauss–Legendre):
      - 記号:`P(ω, ω) = M_1(ω) − M_0(ω)` と、16 層の核を平面波にかけた結果は、10⁻¹⁵ で合う。
      - **式の x、y は、T 層かけて上げた Gauss 積分の値(`csramp_reference.py`、1/T² で外挿)と合う**:

        | β/k、格子、幅 | | x | y | x + y |
        |---|---|---|---|---|
        | 0.1、16×16、6 | 式 | 0.21264 | −0.05221 | 0.16043 |
        | | T = 4、8、F | 0.21259 | −0.05225 | 0.16035 |
        | | T = 4、8、F′ | 0.21258 | −0.05226 | 0.16031 |
        | 0.05、20×20、8 | 式 | 0.50543 | 0.01573 | 0.52115 |
        | | T = 8、16、F | 0.50537 | 0.01570 | 0.52106 |
        | | T = 8、16、F′ | 0.50531 | 0.01564 | 0.52095 |

        式と外挿の値の差は 2×10⁻⁴ 以下で、外挿の残りの大きさである。式の x − y は 0.26485 と 0.48970、e は 0.26484 と 0.48967。
      - **χ の上げ方の形に依らない**(計算の前に書いた予想):χ = s²(3 − 2s)(s は、上げる層のうちの通った割合)で上げると、β/k = 0.1 で、T = 8、16 の x + y は F で 0.15972、0.16024、F′ で 0.15844、0.15991。外挿すると 0.16041 と 0.16040 で、式の 0.16043 と合う。
        予想には「T = 16 で 5×10⁻⁴ 以内」とも書いた。F′ の 0.00052 は、これをわずかに超える。
      - **格子と幅への依り方**:β/k = 0.1 では、式の x + y は、幅が同じなら 16×16 と 32×32 で 10⁻⁷ まで同じである(Φ_x と Φ_y のそれぞれは 10⁻³ 違う。長い辺だけの寄与で、それだけではゲージ不変でないためと考えている)。幅を 4、5、6、7 と広げると 0.15975、0.16036、0.160428、0.160429。
        幅は 1/m(m = k/(2πβ))より十分大きく取る必要がある。β/k = 1 では、幅 30、46、62、94(格子は 64×64 から 192×192)で 0.001914、0.001984、0.001990、0.001991。
        β/k = 1/125 では、96×96 の幅 30 と 46 で 6.1097 と 6.1088、幅 30 の 64×64 と 96×96 で 6.1102 と 6.1097。小さい β/k では、5 桁目が、幅、格子、χ の積分の点の数で動く。
    - **値**(64×64 から 128×128、幅 30 から 62。同じ計算の numpy 版で、レポジトリにはない。`csadiabatic_reference.py` が計算するのは 0.1 と 0.05。書いた桁は、2 つの格子と幅で同じである。ただし 0.3、0.2、1/80 は格子 1 つだけ):

      | β/k | 1 | 0.5 | 0.3 | 0.2 | 0.1 | 0.05 | 0.03 | 0.02 | 1/64 | 1/80 | 1/100 | 1/125 |
      |---|---|---|---|---|---|---|---|---|---|---|---|---|
      | m | 0.159 | 0.318 | 0.531 | 0.796 | 1.59 | 3.18 | 5.31 | 7.96 | 10.2 | 12.7 | 15.9 | 19.9 |
      | x + y(式) | 0.00199 | 0.00779 | 0.02094 | 0.04517 | 0.1604 | 0.5211 | 1.138 | 1.996 | 2.745 | 3.618 | 4.720 | 6.109 |
      | (x + y)/m² | 0.0786 | 0.0769 | 0.0744 | 0.0713 | 0.0633 | 0.0514 | 0.0405 | 0.0315 | 0.0265 | 0.0223 | 0.0186 | 0.0154 |
      | (x + y)/m | 0.0125 | 0.0245 | 0.0395 | 0.0568 | 0.101 | 0.164 | 0.215 | 0.251 | 0.270 | 0.284 | 0.297 | 0.307 |
      | 層 1 つ、F | | | 0.0209 | | 0.150 | 0.407 | 0.731 | 1.108 | 1.415 | 1.762 | 2.196 | 2.738 |
      | 層 1 つ、F′ | | | 0.0201 | | 0.124 | 0.282 | 0.466 | 0.719 | 0.959 | 1.251 | 1.638 | 2.141 |

      - v0.71.0 の外挿の値(0.160、0.521、1.14、2.00)と合う。β/k = 1/64 の値は、計算の前に 2.7 ほどと予想していた。
      - **整数にならず、β/k に依る。** m が大きいところでは、m にほぼ比例して大きくなる。(x + y)/m は 0.27 から 0.31 へ、まだゆっくり増えている(極限があるかどうかは分からない)。β/k ≤ 1/64 では、層 1 つの値の 1.9〜2.2 倍(F)、2.9 倍ほど(F′)である。
      - m が小さいところでは、m² に比例する形である。(x + y)/m² は、β/k = 0.5、1、2 で 0.0769、0.0786、0.0792(β/k = 2 は 256×256、幅 126。幅 94 では 0.0790 で、まだ少し動く)。極限は 1/(4π) = 0.0796 かもしれない(導いていない)。(v0.74.0:導いた。次の項。)
        v0.69.0 の層 1 つの「0.075 m² ほど」は、64×64 までの格子での値である。式の値も、β/k = 1 で 64×64、幅 30 に取ると 0.0756 になるので、そこでは幅が足りていなかったと考えている。層 1 つの値を、大きい格子で計算し直してはいない。
    - 成り立つ条件と、確かめていないこと:
      - 式は、χ の変化への 1 次の応答を、ゆっくりした変化について 1 次まで展開して導いた。高次の項は見積もっていない。数値では、T 層かける場合の補正は 1/T² の形である。
      - 計算したのは、χ が τ だけに依る場合の、静的な line(τ 方向に長い辺)と、σ = (1, 1, 1) から方向 1 の符号を変える 1 回の変更である。ほかの 3 回の変更と、4 回の合計は、計算していない。(v0.74.0:次の項。)
      - 値を、m の関数として閉じた形では書いていない(運動量の和と χ の積分は数値である)。m が大きい極限と小さい極限の係数も、導いていない。(v0.74.0:閉じた形と 2 つの係数は、次の項。)
      - 端の関係と、χ が一定の理論で平らな長方形の位相が 0 であることは、数値で確かめた。括弧の中の対称性による説明は、その理由として書いたもので、別に証明はしていない。
      - **解釈**:ゆっくり変える極限の x + y は、層の規則にも、上げ方にも依らない。それでも位相的な量ではなく、β/k で決まる数である。同論文の 7.2 節の「絡み数が 1 変わる」にあたる値は、この極限にも出てこない。同論文は位相の値を書いていない。著者には確かめていない。食い違いとしては、まだ扱わない。
      - 探索では numpy を使った(Claude の環境)。参照実装が再現するのは、β/k = 0.1 と 0.05 の値である。
      - 導出と解釈は Claude によるもので、利用者による確認はまだ。
  - **ゆっくり変えたときの位相の閉じた形:静的な磁束の、自分自身との重なり**(v0.74.0。`ChernSimonsMaxwellSlowChangeRate`。`reference/csslow_reference.py` で確認。同論文の 7.2 節、(7.7)):
    v0.73.0 の式は、χ が一定の理論の核を数値として読んで使っていた。同じ量を閉じた形に書いた。
    - **記号**:q̂ = 2 sin(q/2)、λ = q̂_x² + q̂_y²、m = k/(2πβ)。方向 c の符号を変える変更で、変える前の cup 積のずれを eps、変えた後を eps′ として、
      `C_χ(q) = (1 − χ) cos(q·eps/2) + χ cos(q·eps′/2)`(q = (q_x, q_y))、**`b_χ(q) = m² C_χ / (λ + m² C_χ²)`**。
      b_χ は、χ が一定の理論での静的な line の磁束(全磁束 2π/k を 1 とする)を、plaquette について Fourier 変換したものである(位相の因子を除く)。χ = 0 と 1 では、v0.70.0 の重み(`ChernSimonsMaxwellFramingWeights`)を τ について足したものに等しい。
    - **導出**(最初の変更 (1, 1, 1) → (−1, 1, 1)):
      - 層 1 つで χ を 1 上げると、作用に `−i(k/4π) Q` が足される(v0.69.0 の `χ H(dA, dA)`)。plaquette の中心で Fourier 変換した E = F_xτ、B = F_xy で書くと、
        `Q = Σ_q E(−q; τ₀ + 1/2) [e^{i q_y/2} B(q; τ₀ + 1) − e^{−i q_y/2} B(q; τ₀)]`(層の中の電場と、層の上下の磁束の積)。
      - χ が一定の理論の伝播関数は、横波の上で `G = (1/β) (P_T − (m C/λ) N) / (λ + m² C²)`(N v = q̂ × v。ここでの λ と C は、振動数を含む 3 成分のもの)。Q は場の強さだけで書けているので、ゲージの項は効かない。
      - これを v0.73.0 の式に入れると、
        `Re[∂_ω(G P(ω, 0)) G(0)]_ττ = (m²/(2β)) [−m C² q̂_y²/λ + q̂_x c₁ + 2 m² C² S q̂_x q̂_y / D] / D²`、
        D = λ + m² C²、S = (1 − χ) sin((q_x + q_y)/2) + χ sin((q_y − q_x)/2)、c₁ = (1 − χ) cos(q_y + q_x/2) + χ cos(q_y − q_x/2)(C、S、c₁ は ω = 0 の値)。
        **後ろの 2 項は q → −q で符号が変わるので、運動量の和ではいつも消える**(計算で分かった)。残るのは最初の項だけである。
    - **結果**(π/k を単位とした位相の、χ についての変化率。最初の変更):
      `r_x(χ) = (1/(2 L_x L_y)) Σ_q (2 − 2 cos(q_x w)) (q̂_y²/λ) b_χ(q)²`。r_y は、cos(q_x w) を cos(q_y w) に替えたもの。x = ∫r_x dχ + 端、y = ∫r_y dχ + 端(端は v0.73.0)。
      正方形の格子では、和は磁束の自分自身との重なりになる:

      **`r_x + r_y = Σ_p b_χ(p) [b_χ(p) − b_χ(p + w x̂)/2 − b_χ(p + w ŷ)/2]`**、幅の広い長方形では **`x + y = ∫₀¹ dχ Σ_p b_χ(p)²`**。

      - 磁束がすべて 1 つの plaquette にあれば Σ b² = 1 で、これは枠の 4 分の 1 回転の値(x + y = 1)と同じ数である。磁束が広がっていれば 1 より小さく、符号の交代する磁束があれば 1 を超えうる。
        ただし、式は磁束の 2 次式で、管を回すという描像(磁束の 1 次式)とは別のものである。たとえば、磁束が 2 つの plaquette に半分ずつあれば 1/2 になる。
      - v0.73.0 で見た格子と幅への依り方は、この形から分かる。b は短距離なので、幅が同じなら格子に依らず、幅を広げると落ち着く。r_x と r_y のそれぞれは、q̂_y²/λ が q = 0 で解析的でないので、べきで動く。
      - Σ_p b² の値:β/k = 0.1 で 0.1715(χ = 0)と 0.1535(χ = 1/2)。β/k = 1/64 で 2.426 と 2.740。β/k = 1/64、χ = 0 の磁束は、対角の上に line から外へ 0.809、−0.548、0.372、−0.252、0.170 で、v0.71.0 で場から読んだ値である。
    - **2 つの極限**(無限に大きい格子、幅の広い長方形。`x + y = m⁴ ∫₀¹dχ ∫d²q/(2π)² C_χ²/(λ + m² C_χ²)²`。計算の前に、係数まで書いた):
      - m が小さいとき **x + y → m²/(4π)**。磁束は 1/m² ほどの面積に広がり、∫d²p/(2π)² 1/(p² + 1)² = 1/(4π)。v0.73.0 で「1/(4π) かもしれない」と書いた値である。
      - m が大きいとき **x + y → m/(2√2) − 1 + …**。積分は、C_χ = 0 の曲線(磁束の符号が交代する運動量)に集まる。χ の積分を先に行うと、係数は
        `(1/(2π)) ∫_{|q_x|+|q_y|>π} d²q |q̂_y|/(|q̂_x| λ^{3/2}) = (1/(2√2 π)) (∫₀^π √((1 + sin p)/sin p) dp − π) = 1/(2√2)`。定数の −1 は、数値から読んだ。

        | β/k | 2 | 1 | 0.5 | 0.1 | 1/64 | | | |
        |---|---|---|---|---|---|---|---|---|
        | m | 0.0796 | 0.1592 | 0.3183 | 1.5915 | 10.186 | 50 | 100 | 1000 |
        | x + y | 0.000502 | 0.001991 | 0.007792 | 0.160426 | 2.745409 | 16.7076 | 34.3703 | 352.555 |
        | (x + y)/m² | 0.07925 | 0.07860 | 0.07691 | 0.06333 | | | | |
        | x + y − m/(2√2) | | | | | −0.856 | −0.970 | −0.985 | −0.9985 |

        (x + y)/m² は、m = 0.04、0.02、0.01、0.005 で 0.079473、0.079546、0.079568、0.079575(1/(4π) = 0.0795775)。下の行は −1 に 1.5/m ほどの形で近づく。v0.73.0 の表の β/k = 1/64 から 1/125 の値(2.745、3.618、4.720、6.109)は、m/(2√2) − 1 + 1.5/m と 0.1% 以内で合う。
        χ の積分は閉じた形で行い、q の積分は中点則である(周期的でなめらかな関数なので、粗い格子で 7 桁出る)。m = 50 までは参照実装が計算する。それより先と小さい m は numpy(レポジトリにない)。
    - **4 回の変更と、一周**:もとに戻る 4 回の変更(方向 1、2、1、2 の順)のそれぞれで、v0.73.0 の数値の式のうち q について偶の部分は、`−(m³/(2β)) (q̂_n²/λ) C_χ²/D²`(n は c でない方の方向)である。
      90° の回転は、変更を次の変更に、(x, τ) 面を (y, τ) 面に移す。よって (x₂, y₂) = (y₁, x₁)、(x₃, y₃) = (x₁, y₁)、(x₄, y₄) = (y₁, x₁) で、**4 回のゆっくりした変更を通る長方形の位相は (π/k) × 2(x + y)** になる(端は打ち消す。計算の前に書いた)。
      - 直接の計算(4 つのランプを 1 つの格子に置く。規則 F。16×16、幅 6、β/k = 0.1):T = 4、8、16 で 0.317616、0.319924、0.320610((x, τ) 面と (y, τ) 面の差は 4×10⁻⁶ 以下)。T = 8、16 から外挿すると 0.320838。式は 0.320857。
      - 同論文の言葉では、一周で絡み数が 1 変われば 2 になる量である。ゆっくり変える極限では、β/k = 0.1 で 0.32、β/k = 1/64 で 5.49 で、β/k が 0.03 と 0.05 の間のどこかで 2 を通るだけである。
    - **確かめたこと**(`csslow_reference.py`。標準ライブラリ、6 秒):
      - 閉じた形(3 つの項とも)は、`csadiabatic_reference.py` の数値と、運動量 1 つずつで合う(6 点、相対で 2×10⁻⁹)。4 回の変更の偶の部分も同じ(8 点)。r_x、r_y は `csadiabatic_reference.rates` と 10⁻¹¹(8×8、幅 3)。
        β/k = 0.1、16×16、幅 6 で、∫r_x = 0.0747232、∫r_y = 0.0857052、和は 0.1604284。v0.73.0 の表の値は、どれも 8 桁以上再現する(numpy 版)。
      - **Gauss 積分の場だけから**:χ が一定の理論で、距離 w だけ離した逆符号の static な line 2 本の磁束 B を、場から直接求める(`cslayer_reference.responses`)。
        ∫dχ (Σ B_x² + Σ B_y²)/4 = 0.1604284。射影 q̂_y²/λ を付けると 0.0747232 と 0.0857052。式の値と 10⁻⁹ で合う。振動数も、核の変化も使わない、別の道である。
      - 一周(8×8、幅 3):T = 4、8 から外挿して 0.311593 と 0.311595、式の 2 倍は 0.311724。
      - **Wolfram Language**:`ChernSimonsMaxwellSlowChangeRate[beta, k, chi, {L1, L2}, w]` が {r_x, r_y} を返す(最初の変更。和と三角関数だけの関数)。
        テスト `Villain-chern-simons-maxwell-slow-change-rate`:参照実装の値と 10⁻¹⁰(16×16 と 12×16)、χ と 1 − χ、k と −k で同じ、16×16 と 32×32 で和が 10⁻⁷ まで同じ、Simpson の和が 0.1604284 から 10⁻⁶。
        テスト `Villain-chern-simons-maxwell-slow-change-overlap`:χ = 0 と 1 で、r_x + r_y が、`ChernSimonsMaxwellFramingWeights` を τ について足して作った磁束の重なりと合う(10⁻¹²。β/k = 1/64 では 10⁻¹⁰ で、値は 2.376)。
        v0.70.0 の重みは (7.7) の恒等式から導いたもので、この項の導出とは別である。
    - 成り立つ条件と、確かめていないこと:
      - v0.73.0 の式(χ の傾きについて 1 次)の書き直しである。その条件は変わらない。
      - 導出の途中の式(Q の形、伝播関数)は、別々には確かめていない。最後の形を、運動量 1 つずつで数値と比べた。
      - m が大きいときの定数 −1 と、次の項(1.5/m ほど)は、数値から読んだもので、導いていない。m が小さいときの補正も導いていない。(v0.79.0:定数 −1 は導いた。次の項の係数 3/2 は、数値のままである。)
      - x − y = e を同じ形に書くことは、していない(端の寄与が要る)。
      - Wolfram Language の関数は最初の変更だけである。ほかの 3 回は、回転と鏡映で移るので、関数にしていない。
      - **解釈**:ゆっくり変える極限の位相は、静的な磁束の形だけで決まる。絡み数にあたる数 1 になるのは Σ b² = 1 のときで、この理論の磁束は、小さい m では広がり、大きい m では符号を交代させながら広がるので、β/k の 1 点を除いてそうならない。
        同論文の 7.2 節の主張とどう関係するかは、分からない。同論文は位相の値を書いていない。著者には確かめていない。食い違いとしては、まだ扱わない。
      - 層 1 つの値(v0.69.0 の「0.075 m² ほど」)は、計算し直していない。(v0.75.0:次の項。)
      - 探索では numpy を使った(Claude の環境)。新しい関数とテストは、Wolfram の kernel のない環境で書いた。利用者の環境での実行の記録は 9 節。
      - 導出と解釈は Claude によるもので、利用者による確認はまだ。
  - **層 1 つで cup 積を変える場合を、磁束の鎖として解く**(v0.75.0。`ChernSimonsMaxwellLayerPhases`。`reference/cschain_reference.py` で確認。同論文の 7.2 節、Fig. 21):
    v0.68.0 から v0.71.0 では、層 1 つで規約を変えたときの位相を、Gauss 積分の数値として求めていた。それが、運動量ごとに 1 つの式で書けることが分かった。
    - **記号**:運動量 (q_x, q_y) を決める。h = (2 sin(q_x/2), 2 sin(q_y/2))、λ = h_x² + h_y²、m = k/(2πβ)。B_τ は slice τ の上の F_xy、E_τ = (F_xτ, F_yτ) は slice τ と τ + 1 の間の層の上の場の強さ(どちらも、plaquette の中心で Fourier 変換したもの)。
      χ_τ は層 τ の上の χ の値で、`φ_τ = (1 − χ_τ) e^{i(q_x+q_y)/2} + χ_τ e^{i(q_y−q_x)/2}`(最初の変更 (1, 1, 1) → (−1, 1, 1))。
    - **運動方程式**(積が `InterpolatedCup`、つまり規則 F のとき。source は、τ 方向の link の上の静的な J。計算の前に書いた):
      - (G) `h·E_τ + (m/2)(φ_τ B_{τ+1} + φ̄_τ B_τ) = −J/β`
      - (F) `h×E_τ = i(B_{τ+1} − B_τ)`
      - (x) `i h_y (1 − i(m/2)(χ_τ − χ_{τ−1})) B_τ + E_{x,τ} − E_{x,τ−1} − i(m/2)(φ_τ E_{y,τ} + φ̄_{τ−1} E_{y,τ−1}) = 0`
      - (y) `−i h_x B_τ + E_{y,τ} − E_{y,τ−1} + i(m/2)(φ_τ E_{x,τ} + φ̄_{τ−1} E_{x,τ−1}) = 0`

      どの場の強さも、自分のいる層の規約と組になる。層の規則の跡は、(x) の因子 `1 − i(m/2)(χ_τ − χ_{τ−1})` だけである(v0.69.0 の `χ H(dA, dA)` を変分して、(F) で整理すると、こうなる。(x) に h_x、(y) に h_y を掛けて足したものは、(G) と (F) から 0 になる。それも、この因子があって初めて成り立つ)。
    - **磁束の 3 項の漸化式**(複素数の hopping を持つ鎖):
      `t_τ B_{τ+1} + t̄_{τ−1} B_{τ−1} − [λ + 2 − i(m/2) h_y² (χ_τ − χ_{τ−1}) + (m²/4)(|φ_τ|² + |φ_{τ−1}|²)] B_τ = (m/2)(φ_τ + φ̄_{τ−1}) J/β`、`t_τ = 1 − (m²/4) φ_τ²`。
      χ が 0 と 1 の間の値でも成り立つ。規約が一定なら、解は z^τ で、`t z² − κ z + t̄ = 0`(κ = λ + 2 + m²/2)。根の 1 つは単位円の中にあり、`z = 2 t̄/(κ + Δ)`、`Δ² = κ² − 4|t|² = λ(λ + 4) + m²(λ + 4c²)`(c = cos((q_x+q_y)/2))。
      静的な値は `b = −m c/(λ + m² c²)`(J/β を 1 として。v0.74.0 の磁束 b の −1/m 倍)。
    - **層 1 つの変更**(slice s で χ が 0 から 1 に変わる):
      - 規則 F:slice s までは σ の鎖、その上は σ′ の鎖で、slice s の上に項 `i(m/2) h_y²` が 1 つ加わる。slice s の上の磁束は
        `B_s = [(t − K) b − (t′ − K′) b′ − i(m/2) h_x e^{i q_y/2}] / [i(m/2) h_y² − (Δ + Δ′)/2]`(K = (κ + Δ)/2、K′ = (κ − Δ′)/2)。
        下では `b + (B_s − b) w^{s−τ}`(w = 2t/(κ + Δ))、上では `b′ + (B_s − b′) z′^{τ−s}`(z′ = 2 t̄′/(κ + Δ′))。
      - 規則 F′(Fig. 21b の読み):σ の鎖は slice s − 1 まで、σ′ の鎖は slice s からで、その間の bond の hopping が、上向きに `1 − (m²/4) φφ′ + (m/2) h_y e^{i q_y/2}`、下向きに `1 − (m²/4) φ̄φ̄′ − (m/2) h_y e^{−i q_y/2}` になる(2 つの振幅についての 2 つの 1 次式)。
      - **層の規則の違いは、鎖の 1 か所の項の違いである。**
    - **位相**:Stokes の定理で、長方形の位相は、自分の作る場の強さを長方形の plaquette の上で足したものの、実部の半分である。static な line 2 本の場を使うと、端の項なしに(π/k を単位として)
      `x = m Σ_q |j_x|² Im(Σ_τ E_x)/h_x`、`Im Σ_τ E_x = (h_x G − h_y (b′ − b))/λ`、`Im Σ_τ E_y = (h_y G + h_x (b′ − b))/λ`
      (|j_x|² = (2 − 2 cos(q_x w))/(L_x L_y)。G は、h·E の層についての和の虚部で、鎖の解の等比級数の和。y は E_y と h_y で同じ形)。
      幅の広い長方形では、**`x − y = −2m ∫d²q/(2π)² (b′ − b)/(h_x h_y)`** で、規則に依らず、象限の磁束の差 e になる。**`x + y = 4m ∫d²q/(2π)² G/λ`** で、規則に依る。
      (v0.73.0 の式では、link ごとの和に分けたので、端の項が要った。面の上の和では現れない。)
    - **確かめたこと**(`cschain_reference.py`。標準ライブラリ、7 秒):
      - 漸化式:Gauss 積分の場から作った B_τ が、step と、5 層かけて上げる場合(χ が 0 と 1 の間)の両方で、すべての slice で満たす(3 つの運動量、32 slice。ずれは 2×10⁻¹⁵ 以下)。
      - step のまわりの磁束:q = (0.7, 1.9)、β/k = 0.1 で、step の slice の上の B は −0.20380588 + 0.00106325 i(F)、−0.24157284 − 0.02262428 i(F′)。前後 11 slice で、鎖の解と 3×10⁻⁸ で合う。静的な値は −0.12908 と −0.27127。
      - **位相**(16×16、幅 6。Gauss 積分は 16×16×40 と 16×16×48):

        | β/k | 規則 | x(鎖) | y(鎖) | x(Gauss 積分) | y(Gauss 積分) |
        |---|---|---|---|---|---|
        | 0.1 | F | 0.2074708 | −0.0572965 | 0.2074708 | −0.0572965 |
        | 0.1 | F′ | 0.1946113 | −0.0702635 | 0.1946113 | −0.0702635 |
        | 0.05 | F | 0.4481461 | −0.0412363 | 0.4481462 | −0.0412363 |
        | 0.05 | F′ | 0.3857135 | −0.1036774 | 0.3857136 | −0.1036774 |

        x と y が、別々に合う。β/k = 1/64 では、16×16×64 の Gauss 積分との差が 5×10⁻⁴ ある(鎖は τ 方向に無限。下の「減衰」を参照)。
      - **Wolfram Language**:`ChernSimonsMaxwellLayerPhases[beta, k, {L1, L2}, w]` が {x, y} を返す(規則 F。パッケージの積 `InterpolatedCup` の規則である。F′ は Wolfram Language の積として定義していないので、関数にしていない)。
        テスト `Villain-chern-simons-maxwell-layer-phases`:参照実装の値と 10⁻¹⁰(16×16、12×16、32×32)、k と −k で同じ、32×32・幅 14 で x − y = 0.26484(e)。
        テスト `Villain-chern-simons-maxwell-layer-position`:位置空間の Gauss 積分(v0.72.0 の関数。4×4×16、χ は site の上の step、2×8 の長方形)の log W が参照実装の値と 10⁻⁹ で合い、その位相が鎖の値と 4×10⁻⁴ で合う(差は、τ 方向の長さが有限であることによる)。
        Lattice の層の積の定義から出発する計算と、この項の式との、Wolfram Language の中での比較である。
    - **無限に大きい格子、幅の広い長方形での x + y**(numpy。q の格子 1024 と 2048 で 6 桁同じ。0.3、0.1、0.05 は、参照実装も格子 96 で計算して、5 桁同じ):

      | β/k | 2 | 1 | 0.5 | 0.3 | 0.1 | 0.05 | 0.03 | 0.02 | 1/64 | 1/80 | 1/100 | 1/125 |
      |---|---|---|---|---|---|---|---|---|---|---|---|---|
      | F | 0.000502 | 0.001992 | 0.007798 | 0.020924 | 0.150098 | 0.406667 | 0.730515 | 1.106790 | 1.414055 | 1.762086 | 2.195682 | 2.737278 |
      | F′ | 0.000501 | 0.001984 | 0.007687 | 0.020176 | 0.124341 | 0.281823 | 0.465852 | 0.718900 | 0.957534 | 1.250919 | 1.637627 | 2.139891 |
      | ゆっくり(v0.74.0) | 0.000502 | 0.001991 | 0.007792 | 0.020943 | 0.160426 | 0.521148 | 1.138468 | 1.995609 | 2.745409 | 3.617771 | 4.720387 | 6.108688 |
      | x − y = e | 0.003296 | 0.010444 | 0.031182 | 0.066234 | 0.264840 | 0.489667 | 0.654584 | 0.758824 | 0.808625 | 0.845508 | 0.875675 | 0.900159 |

      - v0.70.0、v0.71.0 の値(64×64×128 までの格子の Gauss 積分。F は 0.150、0.407、0.731、1.107、1.415、1.762、2.196、2.738、F′ は 0.124、0.282、0.466、0.719、0.959、1.251、1.638、2.141)と、2×10⁻³ で合う。
        差の大きいのは、F′ の β/k = 1/64(0.959。48×48×96 では 0.958)と 1/125 である。
      - **小さい m**:3 つの行は互いに近づく。(x + y)/m² は、β/k = 1 で 0.0786(F)、0.0783(F′)、0.0786(ゆっくり)、β/k = 2 で 0.0793、0.0792、0.0792。v0.74.0 で導いた極限 1/(4π) = 0.0796 に、3 つとも近づくように見える(層 1 つについては導いていない)。
        v0.69.0 の「0.075 m² ほど」は、64×64 までの格子の大きさの効果だった。
      - **大きい m**:2 つの規則は、同じ係数で大きくなる。`x + y = c₁ m + …`、
        **`c₁ = (1/π) ∫_{−π}^{π} cos²(q/2) / [(1 + √(1 + sin² q))² + 4 cos⁴(q/2)] dq = 0.136688`**。
        積分は、静的な磁束の符号が変わる 2 つの曲線 q_x + q_y = π と q_y − q_x = π に集まる(そこでは λ = 4)。2 つの曲線は同じ量を与える。規則 F について導き、m ≥ 100 の数値を見る前に書いた。
        残りは、m = 50、100、200、500 で、F は 0.008、0.003、0.0005、−0.001、F′ は −0.689、−0.728、−0.748、−0.760。F′ が同じ係数になることは、数値で見た(m = 500 から 1000 の傾きは 0.136687 と 0.136680)。
        ゆっくり変える極限の係数は 1/(2√2) = 0.3536 で、2.6 倍である。
      - **減衰**:鎖の解が slice 1 つで小さくなる因子 |w| は、β/k = 0.1 で 0.03〜0.30、β/k = 1/64 で 0.51〜0.72。m が大きいと、w は `−e^{i(q_x+q_y)} (1 − (2/m)√(λ + 4c²))` に近づく(大きさは 1 に近く、slice ごとに符号が交代する)。それで、小さい β/k では、τ 方向に長い格子が要る。
    - 成り立つ条件と、確かめていないこと:
      - 計算したのは、最初の変更((1, 1, 1) → (−1, 1, 1))の、静的な line である。ほかの 3 回の変更は、回転と鏡映で移るはずだが、計算していない。
      - 規則 F′ は、v0.63.0 での Fig. 21b の読みである。著者には確かめていない。
      - 鎖は τ 方向に無限である。有限の格子との差は、長方形の端と step の間の層の数で決まる。
      - G を、運動量の和をとった後の閉じた形には書いていない。小さい m の極限と、大きい m の定数(F で 0、F′ で −0.76 ほど)は、数値である。F′ の係数も、導いてはいない。
      - T 層かけて変える場合(v0.71.0 の ramp)を、同じやり方で解くことは、していない(漸化式は成り立つ。接続が T + 1 か所になる)。(v0.76.0:次の項で解いた。χ の変わる slice は T か所である。)
      - **解釈**:層 1 つの 2 つの規則と、ゆっくり変える場合の 3 つで、x + y が分かった。どれも β/k で決まる数で、β/k が小さくなると大きくなる。表の範囲では、枠の 4 分の 1 回転の値 1 を、それぞれ 1 回だけ通る(F は β/k = 0.03 と 0.02 の間、F′ は 1/64 と 1/80 の間、ゆっくりの場合は 0.05 と 0.03 の間。v0.70.0 で見た F′ の 0.96 は、その手前の値である)。
        同論文の 7.2 節の主張とどう関係するかは、分からない。同論文は位相の値を書いていない。食い違いとしては、まだ扱わない。著者には確かめていない。
      - 探索では numpy を使った(Claude の環境)。新しい関数とテストは、Wolfram の kernel のない環境で書いた。利用者の環境での実行の記録は 9 節。
      - 導出と解釈は Claude によるもので、利用者による確認はまだ。
  - **χ を何層かかけて変える場合を、同じ鎖で解く**(v0.76.0。`ChernSimonsMaxwellLayerPhases[beta, k, {chi1, …, chin}, {L1, L2}, w]`。`reference/csprofile_reference.py` で確認。同論文の 7.2 節):
    v0.75.0 の漸化式は、層の上の χ がどんな値でも成り立つ。χ が下で 0、続く T − 1 層で χ_1, …, χ_{T−1}、上で 1 のとき、χ の変わる slice は T か所で、その上の磁束は 3 重対角の連立 1 次方程式の解になる。
    T = 1 が v0.75.0、χ_j = j/T が v0.71.0 の ramp である(規則 F、つまりパッケージの積 `InterpolatedCup` の規則。規則 F′ は扱っていない)。
    - **式**(計算の前に書いた。記号は v0.75.0。χ_0 = 0、χ_T = 1 とし、χ の変わる slice を j = 0, …, T − 1 と数える。slice j の下の層が χ_j、上の層が χ_{j+1}):
      `t_{j+1} B_{j+1} + t̄_j B_{j−1} − d_j B_j = (m/2)(φ_{j+1} + φ̄_j)`、`d_j = λ + 2 − i(m/2) h_y² (χ_{j+1} − χ_j) + (m²/4)(|φ_{j+1}|² + |φ_j|²)`。
      両端は `B_{−1} = b + w(B_0 − b)`、`B_T = b′ + z′(B_{T−1} − b′)` で閉じる(対角に (κ − Δ)/2 と (κ − Δ′)/2、右辺に −b(t̄_0 − (κ − Δ)/2) と −b′(t_T − (κ − Δ′)/2) が加わる)。
      `G = −(m/2) Im[(B_0 − b)(φ + φ̄w)/(1 − w) + Σ_{j=1}^{T−1} (φ_j B_j + φ̄_j B_{j−1}) + (B_{T−1} − b′)(φ′z′ + φ̄′)/(1 − z′)]` で、位相の式は v0.75.0 と同じである。
    - **確かめたこと**(`csprofile_reference.py`。標準ライブラリ、6 秒):
      - T = 1 は v0.75.0 の式になる(10⁻¹⁶)。2 層と 5 層の ramp で、χ の変わる slice と前後 4 slice の磁束が、Gauss 積分の場と 2×10⁻⁷ で合う。
      - **位相**(16×16、幅 6、β/k = 0.1。Gauss 積分は `csramp_reference.phases`。T = 8 だけ 16×16×56、ほかは 16×16×40):

        | T | x(鎖) | y(鎖) | x(Gauss 積分) | y(Gauss 積分) |
        |---|---|---|---|---|
        | 1 | 0.2074708 | −0.0572965 | 0.2074708 | −0.0572965 |
        | 2 | 0.2103119 | −0.0545106 | 0.2103119 | −0.0545106 |
        | 4 | 0.2118245 | −0.0530106 | 0.2118245 | −0.0530106 |
        | 8 | 0.2124007 | −0.0524368 | 0.2124008 | −0.0524368 |

        x と y が別々に合う(差は x で 3×10⁻⁸、y で 2×10⁻⁹)。β/k = 0.05、T = 2 では、16×16×64(長方形 6×44)で 10⁻⁹。16×16×56 では 5×10⁻⁶ の差が残った(長方形の両端が、周期境界を通して 12 slice しか離れていない)。
      - **x − y は profile に依らない**:h×E の層についての和は、どんな profile でも i(b′ − b) である。幅の広い長方形で x − y = e。32×32、幅 14 で、T = 1、2、4、8 の x − y は 0.26483995(互いの違いは 10⁻¹⁰)。
      - **Wolfram Language**:`ChernSimonsMaxwellLayerPhases[beta, k, {chi1, …, chin}, {L1, L2}, w]`(5 引数。{} が層 1 つ、{1/T, …, (T − 1)/T} が T 層の ramp)。4 引数の定義は変えていない。
        テスト `Villain-chern-simons-maxwell-profile-phases`:{} が 4 引数の値と 10⁻¹²、{1/2}、{1/4, 1/2, 3/4}、{0.2, 0.9} が参照実装の値と 10⁻¹⁰、k と −k で同じ、32×32・幅 14 で x − y が層 1 つと同じ、x + y が 0.150098 < 0.155779 < 0.160426。
        テスト `Villain-chern-simons-maxwell-profile-position`:位置空間の Gauss 積分(v0.72.0 の関数。4×4×16、χ は t = 8 で 1/2、t ≥ 9 で 1、2×8 の長方形)の log W が参照実装の値と 10⁻⁹ で合い、その位相が鎖の値と 7×10⁻⁴ で合う(差は、τ 方向の長さが有限であることによる)。
        新しい関数は、Python に 1 行ずつ移したもので、参照実装の値と 10⁻¹² で合うことを見た(Wolfram の kernel での実行ではない)。
    - **T を大きくしたとき**(無限に大きい格子、幅の広い長方形、直線の ramp。β/k = 0.1 は参照実装も計算する。ほかは numpy と C):

      | β/k | T = 1 | 2 | 4 | 8 | 16 | 32 | ゆっくり(v0.74.0) | T²(ゆっくり − 値) の極限 |
      |---|---|---|---|---|---|---|---|---|
      | 0.1 | 0.150098 | 0.155779 | 0.158807 | 0.159961 | 0.160303 | 0.160394 | 0.160426 | 0.0330 |
      | 0.05 | 0.406667 | 0.469526 | 0.503323 | 0.516014 | 0.519796 | 0.520804 | 0.521148 | 0.357 |
      | 0.02 | 1.106790 | 1.470493 | 1.764340 | 1.915657 | 1.972613 | 1.989581 | 1.995609 | 6.30 |
      | 1/64 | 1.414055 | 1.898477 | 2.332044 | 2.589649 | 2.698241 | 2.732769 | 2.745409 | 13.3 |

      - v0.71.0 の Gauss 積分の値(T = 16 で 0.160、0.520、1.972、β/k = 0.02 の T = 32 で 1.990)と合う。
      - ゆっくり変える値との差は 1/T² で落ちる(v0.71.0 で数値から見た速さ。係数は予想していなかった)。係数を m³ で割ると、β/k = 0.3、0.1、0.05、0.03、0.02、1/64、1/100、1/125 で 0.0032、0.0082、0.0111、0.0121、0.0125、0.0126、0.0127、0.0127。m = 50、100、200 でも 0.0127。大きい m で 0.0127 m³/T² ほどである。
    - **大きい m**(計算の前に書いた 3 つのうち、1 つは半分だけ合い、2 つは外れた):
      - **(a) T を固定したとき**:x + y = c₁ m + …、c₁ = 0.136688 は層 1 つの係数である。これは予想のとおり(曲線 q_x + q_y = π の近くでは、最初の slice より上の層は、1/m の 1 次まで B_1/B_0 を通してしか効かず、分母が層 1 つの場合と同じになる)。
        しかし「残りは有界」という予想は、T が偶数のとき(計算したのは 2、4、6、8)外れた。x + y − c₁ m は

        | m | 20 | 50 | 100 | 200 | 500 | 1000 | 2000 |
        |---|---|---|---|---|---|---|---|
        | T = 1 | 0.018 | 0.008 | 0.003 | 0.001 | −0.001 | −0.002 | −0.002 |
        | T = 2 | 0.874 | 1.455 | 2.011 | 2.741 | 4.131 | 5.670 | 7.831 |
        | T = 3 | 1.446 | 2.384 | 3.033 | 3.545 | 3.968 | 4.137 | 4.228 |
        | T = 4 | 1.783 | 2.986 | 3.915 | 4.942 | 6.624 | 8.322 | 10.599 |
        | T = 5 | 2.080 | 3.706 | 4.989 | 6.272 | 7.714 | 8.457 | 8.913 |

        T = 2 は、m ≥ 200 で 0.165 √m + 0.4 ほどで大きくなり、T = 3 は 4 あまりで止まるように見える。
        後から考えた理由:1/m の展開には m|φ_j|² ≫ 1 が要る。|φ_j|² = 1 − 4χ_j(1 − χ_j) sin²(q_x/2) なので、χ = 1/2 の層は q_x = π で φ = 0 になり、そこでは上下の slice を(主な次数で)つながない。T が奇数なら |φ_j|² の最小は 1/T² である。
        この理由を考えた後で、T = 3、5 の m ≥ 500 を計算した(T = 3 の m ≤ 200 は、その前に見ていた)。√m の係数は導いていない。
      - **(b) T の尺度**:ゆっくり変える値になるのは、T が m に比べて大きいときである。予想は m² だった(運動量 1 つが共鳴 m C_χ = O(1) を通るのに T/m 層ほど、磁束が緩和するのに m 層ほどかかる)。
        この見積もりは、磁束については正しいが、位相については外れた。(x + y)/(ゆっくり変える値) は T/m の関数になる:

        | T/m | 0.04 | 0.08 | 0.16 | 0.32 | 0.64 | 1.28 | 2.56 | 5.12 |
        |---|---|---|---|---|---|---|---|---|
        | m = 50 | 0.4962 | 0.5878 | 0.7136 | 0.8431 | 0.9357 | 0.9795 | 0.9944 | 0.9986 |
        | m = 100 | 0.5116 | 0.6020 | 0.7220 | 0.8473 | 0.9375 | 0.9801 | 0.9945 | 0.9986 |
        | m = 200 | 0.5208 | 0.6088 | 0.7260 | 0.8494 | 0.9383 | 0.9804 | 0.9946 | 0.9986 |
        | m = 400 | 0.5255 | 0.6119 | 0.7280 | 0.8505 | 0.9387 | 0.9805 | 0.9947 | 0.9986 |

        (T を固定して m を大きくすると、(a) により c₁/(1/(2√2)) = 0.3866 に近づく。)
        例(m = 40、q = (2.0, 2.2)。参照実装が計算する):T = 160 で、x + y に入る和 G(q) + G(−q) は 1.1941 で、T = 2560 の値 1.2003 と 0.6% しか違わない。一方、χ の変わる slice の上の磁束は、下の層の静的な磁束(最大 0.204)から 0.118 まで離れている。T = 2560 では 0.014。
        **磁束は静的な値に追いついていないのに、位相はゆっくり変える値になっている。**
        理由として考えていること(鎖については導いていない):位相は層についての和である。極を一定の速さで通る模型 `ψ′ = −(γ + i v τ)ψ + s` では、ψ の τ についての積分は、どの γ でも π s/v で、通る速さと緩和の比に依らない。
        この関数は profile の形に依る。χ = s²(3 − 2s) では、m = 100 の T/m = 0.32、1.28 で 0.7950、0.9676(直線は 0.8473、0.9801)。
      - **(c) x + y は、計算したどの m でも、T について単調に大きくなる**(大きい m で一度小さくなる、という推測は外れた)。
    - 成り立つ条件と、確かめていないこと:
      - 規則 F だけである。規則 F′(Fig. 21b の読み)で何層かかけて変える場合は、v0.71.0 の Gauss 積分の値しかない。
      - 計算したのは、最初の変更((1, 1, 1) → (−1, 1, 1))の、静的な line である。大きい m の表は、直線の ramp。
      - T/m の関数、係数 0.0127、√m の係数は数値で、導いていない。(a) と (b) の理由は、後から考えたものである。
      - 鎖は τ 方向に無限である。
      - **解釈**:層 1 つの場合(v0.75.0)と、ゆっくり変える場合(v0.74.0)の間がつながった。どの T でも、x + y は β/k と T で決まる数である。
        同論文の 7.2 節の主張とどう関係するかは、分からない。食い違いとしては、まだ扱わない。著者には確かめていない。
      - 探索では numpy と C を使った(Claude の環境)。新しい関数とテストは、Wolfram の kernel のない環境で書いた。利用者の環境での実行の記録は 9 節。
      - 導出と解釈は Claude によるもので、利用者による確認はまだ。
  - **cup 積の規約の一周(4 回の変更)を、1 本の鎖として解く**(v0.77.0。`ChernSimonsMaxwellCyclePhases`。`reference/cscycle_reference.py` で確認。同論文の 7.2 節、Fig. 21、22):
    規約 (1, 1, 1) → (−1, 1, 1) → (−1, −1, 1) → (1, −1, 1) → (1, 1, 1) を、τ に沿って並べる(v0.74.0 の一周。変更は方向 1、2、1、2 の符号。どれも規則 F、つまりパッケージの積 `InterpolatedCup` の規則)。
    - **式**(計算の前に書いた。形は対称性から決め、符号は確かめた):符号 (ε_x, ε_y) の規約では `φ = e^{i(ε_x q_x + ε_y q_y)/2}`、C = Re φ、静的な値は b = −m C/(λ + m² C²)。
      4 回のどの変更でも、v0.75.0 の漸化式が、χ の変わる slice の上の項 `−i(m/2) h_n² Δχ`(n は、符号を変えない方の方向)とともに成り立つ:
      `t_τ B_{τ+1} + t̄_{τ−1} B_{τ−1} − [λ + 2 − i(m/2) h_n² Δχ_τ + (m²/4)(|φ_τ|² + |φ_{τ−1}|²)] B_τ = (m/2)(φ_τ + φ̄_{τ−1}) J/β`。
      理由:2 つの空間方向の運動方程式の発散が消えるには、項 (m/2) ε_c ε_n h_x h_y Δχ B が要る(C_後 − C_前 = ε_c ε_n h_x h_y/2。符号は変更の前のもの)。
      この項が、符号を変える方向 c の方程式に入るとすると(最初の変更から、x ↔ y の対称性で決めた。導いてはいない)、漸化式には、c = 1 なら +i(m/2) ε_c ε_n h_y² Δχ B、c = 2 なら −i(m/2) ε_c ε_n h_x² Δχ B が入る。ε_c ε_n は一周で +1、−1、+1、−1 なので、4 回とも同じ符号になる。
      したがって一周の全体が、ramp と、規約が一定の層を含めて、1 つの 3 重対角の連立方程式である。両端は同じ規約なので、一周を通る長方形の位相は `X = m Σ_q |j_x|² G/λ`、`Y = m Σ_q |j_y|² G/λ`(v0.75.0 の第 2 項はない)。幅の広い長方形で X = Y。
    - **4 つのホモトピーの和**:段差の関数 χ_k(τ ≥ τ_k で 1)から作った積 `InterpolatedCup[χ_0, σ_0, 1] + Σ_{k=1}^{3} (InterpolatedCup[χ_k, σ_k, c_k] − DisplacedCup[σ_k])` が、この一周である(σ_k は k 回目の変更の前の規約)。
      周期的な格子では、4 つの χ_k が τ = 0 でそろって 0 に戻る。そこでは、4 つのホモトピーの項が足されて **(dA)_xy(o + τ̂)²**(plaquette を通る磁束の 2 乗)になる(参照実装で、cube の項を数えた)。
      鎖の言葉では、4 回の変更の項の和 −i(m/2)(2h_x² + 2h_y²) = −i m λ が、これにあたる。(v0.63.0 で、4 つのホモトピーの和は次数 −2 の演算 K の境界だと書いた。作用の中では、その和がこの項になる。)
    - **確かめたこと**(`cscycle_reference.py`。標準ライブラリ、6 秒):
      - 鎖の磁束は、一周のすべての slice と前後 3 slice で、Gauss 積分の場(`csslow_reference.Cycle`)と 10⁻¹³ で合う(層 1 つずつで間が 1 層と 3 層、2 層の ramp で間が 1 層、3 層の ramp で間が 2 層。3 つの運動量)。項の符号を逆にすると、0.09〜0.19 ずれる。
      - **位相**(16×16、幅 6、β/k = 0.1。Gauss 積分は 16×16×40 と 16×16×48):

        | 変更 | X = Y(鎖) | X、Y(Gauss 積分) |
        |---|---|---|
        | 層 1 つずつ、続く 4 つの slice | 0.284088026 | 0.284088025、0.284088027 |
        | 層 1 つずつ、間に 3 層 | 0.298609910 | 0.298609910、0.298609910 |
        | 2 層の ramp、間に 2 層 | 0.308783024 | 0.308783023、0.308783024 |

        4 層、8 層の ramp(間に 5 層)では 0.317618、0.319925 で、v0.74.0 の値(長さ 48、64 の格子の Gauss 積分で 0.317616、0.319924)と 2×10⁻⁶ で合う。12×16、幅 5 では X = 0.284482881、Y = 0.284442404(正方形でないと、有限の幅では X ≠ Y)。
      - **Wolfram Language**:`ChernSimonsMaxwellCyclePhases[beta, k, {L1, L2}, w]` が {X, Y} を返す(4 回の変更を、続く 4 つの slice で)。`ChernSimonsMaxwellCyclePhases[beta, k, {T, n}, {L1, L2}, w]` は、変更を T 層の ramp にし、変更の間に規約が一定の層を n 層置く({1, 1} が最初の形)。
        テスト `Villain-chern-simons-maxwell-cycle-phases`:参照実装の値と 10⁻¹⁰({1, 1}、{1, 3}、{2, 2}、12×16)、k と −k で同じ、16×16 で X = Y、X が 0.284088 < 0.298610 < 0.300349(変更 1 つの x + y の 2 倍)。
        テスト `Villain-chern-simons-maxwell-cycle-position`:位置空間の Gauss 積分(v0.72.0 の関数。4×4×20。積は、上の「4 つのホモトピーの和」の式を、純関数として書いたもの。χ_k は t ≥ 8、9、10、11 で 1。2×11 の長方形)の log W が参照実装の値と 10⁻⁹ で合い、その位相が鎖の値と 3×10⁻⁵ で合う。
        Lattice の層の積から出発する計算と、この項の式との、Wolfram Language の中での比較である。t = 0 の項((dA)_xy²)のない一周との差は、この長方形では 10⁻⁶。
        新しい関数は、Python に 1 行ずつ移したもので、参照実装の値と 10⁻¹² で合うことを見た(Wolfram の kernel での実行ではない)。
    - **一周の位相**(無限に大きい格子、幅の広い長方形。4 回の変更を、続く 4 つの slice で。numpy。0.3、0.1、0.05 は参照実装も計算する):

      | β/k | 2 | 1 | 0.5 | 0.3 | 0.1 | 0.05 | 0.03 | 0.02 | 1/64 | 1/80 | 1/100 | 1/125 |
      |---|---|---|---|---|---|---|---|---|---|---|---|---|
      | X | 0.001004 | 0.003982 | 0.015573 | 0.041617 | 0.283896 | 0.702549 | 1.146424 | 1.601111 | 1.954355 | 2.345066 | 2.819231 | 3.390390 |
      | 2(x + y)(離れた 4 回の変更) | 0.001004 | 0.003983 | 0.015596 | 0.041847 | 0.300196 | 0.813333 | 1.461030 | 2.213579 | 2.828110 | 3.524173 | 4.391364 | 5.474556 |

      - 同論文の (7.7) の言葉では、絡み数が 1 変われば X = 2 である(v0.70.0)。(v0.78.0:これは大きさで、符号を含めると X = −2 または +2。管がずれと同じ向きに回る場合は −2 である。次の項。)X は β/k で決まる数で、1/64 と 1/80 の間で 2 を通る。Fig. 18(b) の値 1/64 では 1.95、その両側の 0.02 と 1/80 では 1.60 と 2.35 である。
      - 変更の間の層を増やすと、X は 2(x + y) に近づく(層 1 つずつ。β/k = 0.1 は参照実装も計算する):

        | 間の層 | 1 | 2 | 3 | 4 | 6 | 8 | 12 | 2(x + y) |
        |---|---|---|---|---|---|---|---|---|
        | β/k = 0.1 | 0.283896 | 0.293920 | 0.298427 | 0.299788 | 0.300184 | 0.300197 | 0.300196 | 0.300196 |
        | β/k = 1/64 | 1.954355 | 2.485068 | 2.707216 | 2.786685 | 2.826076 | 2.829481 | 2.828362 | 2.828110 |

        近づき方は単調でない(8 層で、わずかに超える)。
    - **2 つの極限**:
      - **小さい m**:X + Y → m²/π(変更 1 つの m²/(4π) の 4 倍。m の最低次では 4 回の変更が足されるはず、という推測として先に書いた)。β/k = 2 で (X + Y)/m² は 0.31702、離れた 4 回の変更は 0.31703、1/π = 0.31831。
      - **大きい m、間の層の数を固定**:**X + Y = m/5 + 定数**(X = Y = m/10)。計算の前に導いた:曲線 q_x + q_y = π(λ = 4、u = m C)の上で、1 番目と 3 番目の規約の層が共鳴する。層の上の量 `D_l = (m/2)(φ_l B_l + φ̄_l B_{l−1}) + 1` で書くと、主な次数で、
        変更の 4 つの slice の上で `φ_{j+1} D_{j+1} + φ̄_j D_j = i h_n² B_j`、層の中で `B_l = −φ̄_l² B_{l−1}`。間の層を消すと `D_上 = D_下 + 2λ B_0`。`D_下 = 4/(4 + u²) + 2i a`、`D_上 = 4/(4 + u²) − 2i a`、`B_0 = b + a` から `a = −2b/(2 + i)`。
        `G = −(2m u/(4 + u²)) Im a = (4m/5) u²/(4 + u²)²`(曲線の上のどの q_x でも同じ)で、`4m ∫d²q/(2π)² G/λ = m/5`。間の層の数は、主な次数では効かない。
        結果(X + Y − m/5。m = 20 と、m = 50 の間 1 層は参照実装、ほかは C):

        | m | 20 | 50 | 100 | 200 | 500 | 1000 | 2000 |
        |---|---|---|---|---|---|---|---|
        | 間 1 層 | 2.811 | 4.279 | 5.072 | 5.538 | 5.839 | 5.942 | 5.994 |
        | 間 2 層 | 4.864 | 8.067 | 10.078 | 11.363 | 12.227 | 12.529 | 12.682 |
        | 間 3 層 | 6.038 | 11.054 | 14.580 | 17.004 | 18.702 | 19.305 | 19.613 |

        残りは一定の値に近づく(まだ少し増えている)。係数 1/5 は、離れた 4 回の変更の 4 × 0.136688 = 0.5468、ゆっくり変える場合の √2 より小さい。
      - **間の層の数が m ほどのとき**(C。計算で見た):(X + Y)/(離れた 4 回の変更の値) は、(間の層の数)/m の関数になる。

        | 間の層/m | 0.02 | 0.04 | 0.08 | 0.16 | 0.32 | 0.64 | 1.28 |
        |---|---|---|---|---|---|---|---|
        | m = 100 | 0.5500 | 0.7015 | 0.8826 | 1.0067 | 1.0249 | 1.0051 | 1.0001 |
        | m = 200 | 0.5686 | 0.7215 | 0.9001 | 1.0165 | 1.0278 | 1.0053 | 1.0001 |
        | m = 400 | 0.5775 | 0.7314 | 0.9087 | 1.0213 | 1.0292 | 1.0054 | 1.0001 |

        間の層が 0.3 m ほどのところで、離れた場合の値を 3% 超える。間の層が m に比べて少ない極限は (1/5)/0.5468 = 0.366。
    - 成り立つ条件と、確かめていないこと:
      - 規則 F だけである。一周は、この順(方向 1、2、1、2)で、最初の規約は (1, 1, 1)。逆回りは計算していない。
      - 項が「符号を変える方向の方程式に入る」ことは、対称性で決めたもので、導いていない(結果は、Gauss 積分の場と 10⁻¹³ で合う)。
      - 大きい m の定数(6.0、12.7、19.6)、間の層/m の関数は数値で、導いていない。小さい m の極限 m²/π は、数値で近づくことを見ただけである。
      - 鎖は τ 方向に無限である。
      - **解釈**:一周の位相 X も、β/k と、変更の並べ方(間の層、ramp の層の数)で決まる数である。続く 4 つの slice で一周すると、β/k = 1/64 の近くで 2(絡み数 1 にあたる値)を通るが、その前後の値と同じ並びの中の 1 点である(v0.70.0 の F′ の 0.96 と同じ事情)。(v0.78.0:この 2 は、磁束がずれと逆向きに回る場合の値である。)
        同論文の 7.2 節の主張とどう関係するかは、分からない。食い違いとしては、まだ扱わない。著者には確かめていない。
      - 探索では numpy と C を使った(Claude の環境)。新しい関数とテストは、Wolfram の kernel のない環境で書いた。利用者の環境での実行の記録は 9 節。
      - 導出と解釈は Claude によるもので、利用者による確認はまだ。
  - **一周の向きと、正味の磁束の向き**(v0.78.0。`ChernSimonsMaxwellCyclePhases[beta, k, {T, n, -1}, {L1, L2}, w]`。`reference/cssense_reference.py` で確認。同論文の 7.2 節、Fig. 22):
    v0.77.0 では、一周の位相 X を「絡み数 1 にあたる値 2」と比べたが、符号に触れていなかった。v0.71.0(`csflow_reference.py`)の数え方で、符号を含めて整理する。
    README の、層 1 つ(v0.70.0)とゆっくり変える場合(v0.74.0)の文も、値の大きさだけを書いていたので、「または負の値」を補った(この文書のその箇所は、もとから ±2 と書いてある)。
    - **数え方**(v0.71.0):長方形の位相は、static な line 1 本の磁束のうち、line を通る半平面(E:y = y₀、x > x₀。N:x = x₀、y > y₀。W、S)を横切る分の、−2 倍である(τ について足す。全磁束を 1 とし、cup 積のずれ (ε_x, ε_y)/2 が回る向き E → N → W → S を正とする)。
    - **一周では、4 つの半平面を同じだけ横切る**(計算の前に書いた):c_E = c_N = c_W = c_S = −X/2。Gauss 積分の場から数えた値(24×24。4 回の変更を続く 4 つの slice で。line からの距離 6 まで):

      | β/k | c_E | c_N | c_W | c_S | −X/2(鎖。幅 6、12) |
      |---|---|---|---|---|---|
      | 0.1 | −0.14195 | −0.14204 | −0.14195 | −0.14204 | −0.14204、−0.14195 |
      | 1/64 | −0.97703 | −0.97690 | −0.97704 | −0.97690 | −0.97690、−0.97704 |

      **X は正なので、c は負である。正味の磁束で測ると、line の磁束は、ずれの回る向きとは逆向きに line を回る。** β/k = 1/64 では 0.98 周ぶんである。
    - **管がずれについて回る場合**:磁束の管が、ずれと同じ向きに line を 1 周すれば、どの半平面も正の向きに 1 回ずつ横切る。c = 1、X = −2 である(変更 1 つでは c_N = (1 + e)/4、c_E = (1 − e)/4。v0.71.0)。
      同論文の (7.7) の言葉では、絡み数が 1 変わることは X = −2 または X = +2 にあたる。X が β/k = 1/64 と 1/80 の間で通る 2 は、ずれと逆向きに 1 周する場合の値である。
    - **横切る場所**(変更 1 つの場合からの推測として先に書いた):ほとんどが line の隣である。半平面 E を横切る磁束を line からの距離 0、1、2、3、4 で分けると、β/k = 0.1 で −0.0554、−0.0640、−0.0194、−0.0034、−0.0001、1/64 で −0.8795、−0.1654、+0.0457、+0.0200、+0.0021。
    - **逆回りの一周**(計算の前に書いた):規約を (1, 1) → (1, −1) → (−1, −1) → (−1, 1) → (1, 1) の順に並べると、漸化式の項の符号が逆(+i(m/2) h_n² Δχ)になり、位相は、もとの一周の位相の 2 つの方向を入れ替えて符号を変えたものになる:X_逆(L1, L2) = −Y(L2, L1)、Y_逆(L1, L2) = −X(L2, L1)。
      理由:鏡映 x ↔ y で、一周は逆回りに、k は −k に移る。π/k を単位とした位相は k の符号に依らない(v0.77.0 のテスト)。
      確かめたこと:逆回りの一周の Gauss 積分で、磁束が 10⁻¹³、位相が −0.284088027、−0.284088025(鎖は −0.284088026。16×16×40、幅 6、β/k = 0.1)。12×16 と 16×12 で、上の関係が 10⁻¹³。
    - **Wolfram Language**:`ChernSimonsMaxwellCyclePhases[beta, k, {T, n, -1}, {L1, L2}, w]` が逆回りの一周({T, n, 1} は {T, n} と同じ)。テスト `Villain-chern-simons-maxwell-cycle-sense`:{1, 1, 1} が {1, 1} と同じ、12×16 と 16×12 での上の関係(10⁻¹²)、参照実装の値(10⁻¹⁰)、符号。
      新しい定義は、Python に 1 行ずつ移したもので、参照実装の値と 10⁻¹² で合うことを見た(Wolfram の kernel での実行ではない)。
    - 成り立つ条件と、確かめていないこと:
      - 規則 F だけ。半平面を横切る磁束を数えたのは、4 回の変更を続く 4 つの slice で行う場合の、β/k = 0.1 と 1/64 だけである(24×24 の格子、距離 6 まで。鎖の値との差は 10⁻⁵)。
      - 「位相 = −2 ×(横切る磁束)」は v0.71.0 の関係(Stokes の定理)で、ここでは一周について数値で確かめた。
      - **解釈**:同論文は、規約が回ると磁束の profile が回り、絡み数が 1 変わる、と述べる。こちらの計算では、磁束の並ぶ腕は、変更のたびに対角と反対角を移る(v0.71.0)が、正味の磁束はずれと逆向きに line を回り、その量は β/k と変更の並べ方で決まる(続く 4 つの slice で、1/64 のとき 0.98 周、0.02 のとき 0.80 周、1/80 のとき 1.17 周)。
        同論文が絡み数の符号と値をどう数えたかは、分からない。食い違いとしては、まだ扱わない。著者には確かめていない。
      - 導出と解釈は Claude によるもので、利用者による確認はまだ。新しい定義とテストは、Wolfram の kernel のない環境で書いた。利用者の環境での実行の記録は 9 節。
  - **ゆっくり変える極限の、大きい m での定数 −1**(v0.79.0。`ChernSimonsMaxwellSlowChangePhases`。`reference/csconstant_reference.py` で確認。同論文の 7.2 節):
    v0.74.0 で、ゆっくり変える極限の x + y は、大きい m で m/(2√2) − 1 + … と分かった(定数 −1 は数値から読んだ)。v0.78.0 で、管がずれについて 4 分の 1 回るときの値が、符号も含めて −1 と分かった。この 2 つが同じ数なので、定数を導き、磁束の動きと比べた。
    - **χ の積分の閉じた形**(v0.74.0 の参照実装の `wide` が、すでに使っていた形):運動量ごとに、c₀ = cos((q_x + q_y)/2)、c₁ = cos((q_y − q_x)/2)、λ = q̂_x² + q̂_y² として
      `∫₀¹ b_χ² dχ = [Φ(c₁) − Φ(c₀)]/(c₁ − c₀)`、`Φ(C) = (m/2)[arctan(mC/√λ)/√λ − mC/(λ + m²C²)]`(c₁ = c₀、つまり q_x = 0 か q_y = 0 のところでは b² そのもの)。
      v0.74.0 の重みをかけて運動量について足すと、2 つの変化率 r_x、r_y の χ についての積分になる。数値積分(χ を 8 つの区間に分けた Gauss–Legendre)と 10⁻¹³ で合う。
      m が大きいと、変化率は χ について速く変わる:12 点の Gauss–Legendre の誤差は、β/k = 0.1 で 10⁻¹⁵、0.03 で 2×10⁻⁶、1/64 で 10⁻⁴。閉じた形には、この誤差がない。
    - **2 つの角度で書く**:p = (q_x + q_y)/2、r = (q_y − q_x)/2 とすると c₀ = cos p、c₁ = cos r、λ = 4(1 − c₀c₁)。無限に大きい格子の x + y は、独立な 2 つの角度についての `[Φ(cos r) − Φ(cos p)]/(cos r − cos p)` の平均である。
      Φ は p = π/2 と r = π/2 のところで、幅 1/m で変わる。そこで点を細かく取ると、m = 3200 まで計算できる(標準ライブラリで 1 秒以下)。v0.74.0 の `wide` と 10⁻¹² で合う。
    - **大きい m の展開**:

      | m | 25 | 100 | 400 | 1600 | 3200 |
      |---|---|---|---|---|---|
      | x + y − m/(2√2) | −0.940218 | −0.985003 | −0.996250 | −0.999063 | −0.999531 |
      | m ×(上の行 + 1) | 1.49454 | 1.49966 | 1.49998 | 1.50000 | 1.50000 |

      **x + y = m/(2√2) − 1 + 3/(2m) + …**。係数 3/2 は数値から読んだ(次の項は 1/m³ ほど)。
    - **定数は、ちょうど −1**(導出。計算の前に書いた。値そのものは v0.74.0 から知っていた):ε = √λ/m として Φ = (1/ε) f(C/ε)、`f(z) = (arctan z − z/(1 + z²))/2 = (π/4) sgn z − 1/z + …`。
      1. 第 1 項 (π/(4ε))(sgn c₁ − sgn c₀)/(c₁ − c₀) は積分でき、m/(2√2) を与える。
      2. 第 2 項は 1/(c₀c₁)(c₀ = 0 と c₁ = 0 の線の上で主値)。2 つの角度についての平均は、1/cos の 1 周期の主値の積で、0 である。
      3. 展開が一様でないのは、c₀ = c₁ = 0 の点、つまり運動量 q = (0, π) と (π, 0) のまわりだけである。そこでは、両端の cup 積も、間のすべての χ の cup 積も、核が零点を持つ。
         q = (0, π) のまわりで q_x/2 = ε₀a、q_y/2 = π/2 + ε₀b(ε₀ = 2/m)と置くと、被積分関数から第 1 項を引いたものは `[g(a − b) + g(a + b)]/(2a) da db/π²`(g = f − (π/4) sgn)。半径 R の円板の上で
         `(1/π²) ∫ dP g(P) log|(s + P)/(s − P)|`(s = √(R² − P²))になり、R → ∞ で `−(2/π²) ∫₀¹ log((1 + t)/(1 − t)) dt/t = −(2/π²)(π²/4) = −1/2`。
      4. 2 つの運動量で −1。
      確かめたこと:3 の積分は R = 10、100、1000、10000 で −0.4526、−0.4952、−0.49952、−0.499952。numpy で、被積分関数から第 1 項を引いたものを、p = r = π/2 のまわりの半径 0.2 の円板の中と外に分けて積分すると、中は −0.952、−0.988、−0.997、外は −0.040、−0.010、−0.003(m = 200、800、3200)。
    - **2 つの数が同じであること**:定数 −1 は、管がずれについて回るときの値(v0.78.0)と、符号も含めて同じである。一周では X = m/√2 − 2 + 3/m + …。半平面を横切る磁束では c_N + c_E = 1/2 − m/(4√2) − 3/(4m) + …(1/2 が、管が回るときの値)。
      これは 2 つの数についての文で、磁束の動きについての文ではない。次の項。
    - **推測(計算の前に書いた)と結果:外れた**。推測は「ゆっくり変えれば、line から離れた管(距離 d ≥ 2)は、剛体の管のように半平面 N を横切る(c_N(d) → 腕 NE の管 d の磁束)。残りは line の隣にある」。
      β/k = 1/64(m = 10.2)、T 層の ramp、32×32(管の磁束は +0.809、−0.548、+0.372、−0.252、+0.170、−0.115、+0.078、−0.053):

      | T | c_N(d)/(管 d の磁束)、d = 0, …, 7 | c_N | c_E | −2(c_N + c_E) |
      |---|---|---|---|---|
      | 1 | −0.18、+0.18、+0.32、+0.23、+0.26、+0.24、+0.25、+0.24 | −0.157 | −0.556 | 1.425 |
      | 4 | −0.63、−0.09、+0.32、+0.30、+0.34、+0.32、+0.32、+0.31 | −0.388 | −0.785 | 2.346 |
      | 16 | −0.85、−0.34、+0.12、+0.17、+0.25、+0.29、+0.32、+0.33 | −0.480 | −0.877 | 2.713 |

      (最後の列の、ゆっくりの極限は 2.745。)離れた管(d = 6、7)は、どの T でも磁束の 4 分の 1 から 3 分の 1 しか N を横切らない。d = 2 から 5 では、T = 4 の 0.30〜0.34 が、T = 16 で 0.12〜0.29 に減る。正味の磁束は line の隣を、ずれの回る向きとは逆向きに横切る(T = 16 で c_N(0) = −0.687、c_E(0) = −0.717。剛体の管なら +0.809 と +0.047)。
      d ≥ 2 の c_N の和は +0.083、+0.072、+0.020(T = 1、4、16)。剛体の管なら +0.200。
      **ゆっくり変えても、磁束は剛体の管のようには回らない。** 定数 −1 が管の回る値と同じであることは、これでは説明できない。
      T = 32(32×32×176)も同じ様子だが、c_E と c_W が 0.08 違い(ほかの T では 4 桁で同じ)、τ についての和が収束していないと考えて、数値は載せていない(v0.80.0:鎖の解と比べた。次の項)。参照実装は 24×24×96 で T = 1 と 8 を計算する。
    - **Wolfram Language**:`ChernSimonsMaxwellSlowChangePhases[beta, k, {L1, L2}, w]` が {∫r_x dχ, ∫r_y dχ}(補助の `cmSlowIntegral`)。テスト `Villain-chern-simons-maxwell-slow-change-phases`:参照実装の値(10⁻¹⁰)、k と −k、`ChernSimonsMaxwellSlowChangeRate` の Simpson 則(32 区間。差は 2×10⁻⁹)、
      `ChernSimonsMaxwellCyclePhases` の 8 層と 16 層の ramp の一周を 1/T² で外挿した値と、2(∫r_x + ∫r_y) の一致(3×10⁻⁵)。最後のものは、別々に書いた 2 つの関数(v0.77.0 の鎖と、この閉じた形)の比較である。
      新しい定義は、Python に 1 行ずつ移したもので、テストの 7 つの条件を満たすことを見た(Wolfram の kernel での実行ではない)。
    - 成り立つ条件と、確かめていないこと:
      - 展開は、ゆっくり変える極限(v0.73.0 の 1 次の式)、幅の広い長方形、無限に大きい格子、最初の変更((1, 1) → (−1, 1))についてである。有限の T では定数が違う(層 1 つの規則 F で 0、F′ で −0.76 ほど。v0.75.0)。
      - 定数 −1 の導出は Claude によるもので、手で行った。数値(m = 3200 まで)とは合うが、利用者による確認はまだ。主値の扱い(線の上の内側の補正が奇関数として消えること)は、理由として書いただけである。係数 3/2 は導いていない。
      - 半平面を横切る磁束を数えたのは β/k = 1/64 だけで、T ≤ 16。距離 d ≥ 6 での「3 分の 1」は T = 4 と 16 の値で、極限の値として導いてはいない。(v0.80.0:ゆっくりの極限では、比は一定にならず、d とともにゆっくり増える。次の項。)
      - **解釈**:ゆっくりの極限の位相には、m に比例する項 m/(2√2)(C_χ = 0 の曲線から)と、定数 −1(2 つの運動量 (0, π)、(π, 0) から)がある。定数は管の回る値と同じ数だが、磁束は管のようには回っていない。この一致に意味があるかどうかは、分からない。
        同論文の 7.2 節の主張とどう関係するかも分からない。食い違いとしては、まだ扱わない。著者には確かめていない。
      - 新しい定義とテストは、Wolfram の kernel のない環境で書いた。利用者の環境での実行の記録は 9 節。
  - **半平面を横切る磁束を、鎖の解から距離ごとに**(v0.80.0。`ChernSimonsMaxwellHalfPlaneFlux`。`reference/cscrossing_reference.py` で確認。同論文の 7.2 節、Fig. 22):
    v0.71.0 から v0.79.0 では、半平面を横切る磁束 c_E(d)、c_N(d)(line からの距離 d ごと)を、有限の格子の Gauss 積分の場から数えていた。同じ量を、v0.76.0 の鎖の解(τ 方向に無限)から直接書く。
    - **式**(計算の前に、符号と半整数の位置も含めて書いた):運動量ごとの鎖の量 G(層についての h·E の和の虚部)と db = b′ − b(上と下の静的な磁束の差)で
      `c_E(d) = −(m/(L_x L_y)) Σ_q sin(q_x(d + 1/2)) (h_x G − h_y db)/λ`、`c_N(d) = −(m/(L_x L_y)) Σ_q sin(q_y(d + 1/2)) (h_y G + h_x db)/λ`。
      理由:長方形の位相は、plaquette の列についての 2 次形式で、その核は列の差だけに依り、偶である(伝播関数が対称で、τ の和を両側で取るため)。面が +x に延びる line による、列 d の磁束は、核を d′ ≥ 0 について足したもの。G は q → −q で偶の部分だけが効く。
      有限の L_x × L_y の格子で厳密に、v0.76.0 の位相は `x(w) = −2(c_E(0) + … + c_E(w − 1))`、y も同様。c_W(d) = c_E(d)、c_S(d) = c_N(d)。
    - **確かめたこと**:(a) 上の厳密な関係(10⁻¹⁶)。(b) Gauss 積分の場(β/k = 1/64、4 層の ramp、24×24×96。line 2 本の分を足して比べる)と 4×10⁻⁴。(c) v0.79.0 の 32×32 の数値(1、4、16 層)と、3 桁すべて。
      鎖は τ 方向に無限なので、τ の和の範囲を選ぶ必要がない。
    - **ゆっくりの極限**(理由つきの推測として先に書いた。合った):運動量ごとに、G の偶の部分は `(h_y²/(2m)) ∫₀¹ b_χ(q)² dχ`(v0.79.0 の閉じた形)に近づく。差は 1/T²(96×96 の運動量で、最大の差 × T² は 26 から 28)。
      (v0.74.0 の 2 つの変化率が同じ因子 (h_y²/λ) b²/2 を持つこと、端の項が鎖の db の項にあたること、から推測した。)
      したがって、ゆっくりの極限の c_E(d)、c_N(d) は、鎖を解かずに、運動量の和として閉じた形で書ける。β/k = 1/64(m = 10.19):

      | d | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
      |---|---|---|---|---|---|---|---|---|
      | c_N(d) | −0.7129 | +0.2117 | +0.0333 | −0.0388 | +0.0408 | −0.0322 | +0.0242 | −0.0175 |
      | c_E(d) | −0.7282 | −0.1337 | −0.0221 | −0.0038 | −0.0006 | −0.0001 | | |
      | 腕 NE の管 d | +0.8086 | −0.5484 | +0.3717 | −0.2518 | +0.1704 | −0.1152 | +0.0779 | −0.0526 |
      | c_N(d)/管 | −0.882 | −0.386 | +0.090 | +0.154 | +0.240 | +0.280 | +0.311 | +0.333 |

      全体では c_N = −0.4842、c_E = −0.8885(v0.79.0 の x + y = 2.7454、e/2 = 0.404 と合う)。d ≥ 2 の c_N(d) の和は +0.017、管の和は +0.222。16 層の ramp は d = 0 で −0.6874、−0.7171、64 層は −0.7111、−0.7274。
    - **推測(v0.79.0 の数値から。計算の前に書いた)は外れた**:「ゆっくりの極限で、c_N(d)/(管 d の磁束)は、d が大きいと 3 分の 1 ほどの定数に近づく」。
      実際は、比は d とともにゆっくり増え続ける:d = 8、10、13、16 で 0.35、0.37、0.40、0.41、d = 20、24、32、40 で 0.43、0.46、0.52、0.64(192×192 の運動量。numpy)。N を横切る磁束は、管の磁束よりゆっくり減る。
      β/k = 1/125 では d = 8、10、14、20、40 で 0.21、0.27、0.33、0.38、0.44(d ≤ 4 では負)。層 1 つでは、d = 5 から先で一定の 0.24、4 層では 0.31 から 0.32。
      **どの速さでも、比は 1 ではない。磁束は、剛体の管のようには半平面を横切らない**(v0.79.0 の結論を、極限そのもので確かめた)。
    - **v0.79.0 で載せなかった 32 層の ramp**(32×32×176 で c_E と c_W が 0.08 違った):鎖では c_E(d) = c_W(d) で、c_E(d) = −0.7252、−0.1338、−0.0219、−0.0036、c_N(d) = −0.7059、+0.2051、+0.0366、−0.0397、+0.0412、−0.0323、+0.0242、−0.0174。
      格子の値は、τ の和を両側で 8 層ずつ短くすると、これと 2×10⁻³ で合う。長い和では、列ごとに最大 0.008 ずれていた。和の外側の層で何が起きているかは、調べていない。
    - **Wolfram Language**:`ChernSimonsMaxwellHalfPlaneFlux[beta, k, {chi1, …, chin}, {L1, L2}, n]` が {c_E のリスト, c_N のリスト}(距離 0 から n − 1。{} は層 1 つ)。3 番めの引数を `Infinity` にすると、ゆっくりの極限の閉じた形。
      テスト `Villain-chern-simons-maxwell-half-plane-flux`:参照実装の値(10⁻¹⁰)、`ChernSimonsMaxwellLayerPhases` の位相との厳密な関係(ramp で 10⁻¹²。層 1 つでは、4 引数の閉じた形と 10⁻¹⁰)、k と −k、
      ゆっくりの極限の和と `ChernSimonsMaxwellSlowChangePhases` の一致(10⁻¹²)、8 層と 16 層の ramp を 1/T² で外挿した値とゆっくりの極限の一致(5×10⁻⁶)。
      新しい定義は、Python に 1 行ずつ移したもので、テストの 8 つの条件を満たすことを見た(Wolfram の kernel での実行ではない)。
    - 成り立つ条件と、確かめていないこと:
      - 規則 F、最初の変更((1, 1) → (−1, 1))だけ。line 1 本の式で、有限の格子では周期的な像を含む。
      - ゆっくりの極限の式(G の偶の部分の極限)は、数値で確かめただけで(1/T² で近づく)、鎖から導いてはいない。
      - 比の d → ∞ での振る舞い(増え続けるのか、どこかで止まるのか)は、d ≤ 40 の数値だけで、導いていない。
      - 導出と解釈は Claude によるもので、利用者による確認はまだ。新しい定義とテストは、Wolfram の kernel のない環境で書いた。利用者の環境での実行の記録は 9 節。
      - **解釈**:半平面を横切る磁束は、変更の速さに依らず、line の隣(d = 0、1)でほとんど決まり、ずれの回る向きとは逆向きである。離れた管は、その磁束の一部しか運ばない。同論文の「磁束の profile が回る」という記述と、profile(腕の位置)については合うが、磁束の流れは管の回転ではない。
        同論文の 7.2 節の「絡み数が 1 変わる」とどう関係するかは分からない。食い違いとしては、まだ扱わない。著者には確かめていない。
  - まだないもの:spin 構造による違い、非可縮な loop、規約が (x, y) にも依る場合の系統的な計算(v0.72.0 の関数で、小さい格子ではできる)、規則 F′ で何層かかけて変える場合の鎖の解、大きい m での T/m の関数の式。

まだ照合していないもの:framing anomaly の 2π/24、cup 積の規約を回したときの磁束の回転(同 7.2 節の Fig. 22。積の構成は v0.63.0、参照実装での結果は v0.68.0 から v0.80.0、Wolfram Language の関数は v0.72.0、v0.74.0 から v0.80.0)、エッジのスペクトル。
奇数 level の符号は、下の項で arXiv:1902.06756 の定義と照合した(spin 構造ごとの違いが現れる量、たとえば線の演算子を入れた場合は、まだ見ていない)。

**Chen–Tata の Grassmann 積分との照合**(`ChenTataGrassmannSign`。`reference/chentata_reference.py` で確認)

Chen–Tata(arXiv:2106.05274)の (51)、(52) は、立方格子の Gu–Wen 型の Grassmann 積分を任意の次元で定める。3 次元(d が奇数)では、
plaquette ごとに、それを挟む 2 つの立方体の一方に θ、他方に θ̄ を置き、立方体ごとに `θ(3+) θ(2−) θ(1+) θ̄(3−) θ̄(2+) θ̄(1−)` を掛ける(μ± は ±x_μ の向きの面)。
これを式のとおりに実装したものが `ChenTataGrassmannSign` で、上の `GuWenGrassmannSign`(面の順は 1+、2−、3+、1−、2+、3−)と比べる。

- **関数として一致する**:plaquette の対を「θ̄θ の積分が 1」で積分すると、`ChenTataGrassmannSign[dims][n] = GuWenGrassmannSign[dims][n]`。
  面の順は違う(逆向きに読んで出発点をずらしたもの)が、値は同じである。
- **測度の規約で、境界条件が変わる**:同論文の本文は、θ̄θ と θθ̄ のどちらの積分を 1 とするかを書いていない。2 つの規約の差は `(−1)^(n が奇数の plaquette の数)` で、
  coboundary の上では 1、方向 ρ のまっすぐな flux の管の上では `(−1)^(L_ρ)` になる。したがって「θθ̄ の積分が 1」では
  `GuWenGrassmannSign[dims, {(−1)^L₁, (−1)^L₂, (−1)^L₃}]` に等しく、辺が奇数の方向で境界条件(spin 構造)が入れ替わる。辺がすべて偶数なら差はない。
  同論文も、トーラスでは非自明な loop の上の値は局所的な条件では決まらない、と述べている。
- 同論文の性質も、式どおりの実装で成り立つ:(48) の二次の精密化 `σ(a)σ(b) = σ(a + b)(−1)^(Σ a∪₁b)`、(49) の「link の coboundary の上で +1」、
  (50) の `σ(δλ) = (−1)^(Σ λ∪δλ)`(d = 3)。

確かめたこと:参照実装で、2 つの等式(8 つの flux の類と乱数で作った閉じた cochain、3×3×3、3×3×4、3×4×5、4×4×4、2×3×4 の 240 個)と、(48)〜(50)(138 例)。
Wolfram Language のテストでは、3×3×3、3×3×4、4×4×4 の、8 つの類とそれに 4 本の link の coboundary を足したものの上で、2 つの等式と値を確かめる。

**J.-Y. Chen の fermion の経路積分**(arXiv:1902.06756 の (82)、(83)。v0.44.0。`ChenFermionSign`):Xu–Chen の奇数 level の符号 `z_χ[s]` の出典である。
立方体ごとに `ψ(+x) ψ(−z) ψ(+y) ψ̄(−x) ψ̄(+z) ψ̄(−y)` を掛け、plaquette の対を積分する。こちらは質量の因子 `1 + ψ̄ψ` があるので、
測度の規約は「ψ̄ψ の積分が 1」に決まっている。式どおりに実装すると、`GuWenGrassmannSign[dims]` に関数として一致する
(面の順も ψ と ψ̄ の置き方も、ここでの順とも Chen–Tata とも違うが、条件を満たす 12 通りの順の 1 つである)。
参照実装で 5 つの格子の 240 個の閉じた cochain、Wolfram Language のテストで 3 つの格子の 16 個ずつ。
`δm` の上の値が `(−1)^(Σ δm∪m)` であること(奇数 level で Chern–Simons 項の変化を打ち消す符号)もテストにした。
同論文の単体複体の上の構成、(84) の性質の符号の規約との項ごとの対応は、照合していない。

まだ照合していないもの:d が偶数の場合の (52)、同論文の ∪ᵢ の式とここでの ∪ᵢ の規約の項ごとの対応(ここでは、(48) が `∪₁` で成り立つことだけを見た)、
winding による定義(同論文 VI B 1 節)との一致。

**非可換ゲージ群へ:SO(3) の格子ゲージ場の Z₂ の 2-cochain**(v0.52.0。`SO3SpinLift`、`SO3CenterFlux`。`reference/so3flux_reference.py` で確認)

v0.55.0 から、この小節の関数は新しい層 ``Operadica`NonAbelian` `` にある(それまでは Villain の層に置いていた。関数とテストの中身は変えていない。テストは `Tests/NonAbelian.wlt`)。

7 節の「大きな目標」の段階 2 の最初で、Shiozaki–Chen(arXiv:2412.18796)の離散的な w₂ の式 (13)〜(15) の、r = 3・向きづけ可能な場合を、
周期的な立方格子の上に置いたものである(同論文は三角形分割で書いているが、立方格子でも同じように定義できると述べている)。

- **持ち上げ**:link の変数 R ∈ SO(3)(回転角は π 未満)を、その上にある SU(2) の元のうち trace が正のもの u(R) に移す
  (同論文の、角を (−π, π) に取った対数による持ち上げ。`u(Rᵀ) = u(R)⁻¹`)。
- **面の変数**:plaquette のまわりの link を 1、2、3、4 として `W̃ = u(R₁) u(R₂) u(R₃)⁻¹ u(R₄)⁻¹`。Re tr W̃ が正なら z = 0、負なら z = 1。
  W̃ は、SO(3) の plaquette W の持ち上げ u(W) の ±1 倍で、z はその符号である。U(1) の Villain 形式の整数 n にあたる、Z₂ に値を取る 2-cochain である。
- 確かめたこと:
  - 1 つの軸のまわりの回転だけなら、z は U(1) の場の整数 n の mod 2 に等しい(4 つの角の和 = plaquette の角 + 2πn。6×6 の乱数の場の 36 面すべて)。
  - ゲージ変換 `R(x, μ) → g(x) R(x, μ) g(x+μ)ᵀ` で、z は coboundary δη だけ変わる(mod 2。η は link ごとに `u(g R g′ᵀ)` と `u(g) u(R) u(g′)⁻¹` の符号の違い。同論文の (19))。
    したがって閉じた面の上の和 Σz mod 2 は変わらない。SO(3) の束の w₂、つまり 't Hooft の flux である。
  - 二次元トーラスの上の一様な flux c(1 つの軸のまわりの回転で作る 't Hooft のねじれ。5×4)で、Σz は c mod 2(c = 1、2、3。乱数のゲージ変換の後も同じ)。
  - 三次元(4³)で、なめらかな場(小さい回転に乱数のゲージ変換を掛けたもの)では、どの立方体でも δz = 0。乱数の link では δz = 1 の立方体が 36 個あり、
    その数は偶数である。**SO(3) の格子ゲージ理論の Z₂ monopole** にあたる。
- 成り立つ条件:link と plaquette の回転角が π でないこと(π では持ち上げと符号が決まらない。π に近いと桁が落ちる)。
  同論文は「格子が十分細かく、W が単位行列に近い」ことを仮定している。ここでは z を、その仮定なしに trace の符号で定義している。
  そのとき δz ≠ 0 の立方体が現れうる、というのが上の monopole である。
- 同論文の IV 節との関係(v0.53.0 で読んだ):同論文は、この式を、O(r) の link 変数と面の変数 z を力学変数とする模型(spinon への分解と Villain 化)の鞍点として説明している。
  `(−1)^z W̃` が 1 に近い方が確からしい、という重みのもとで最も確からしい z が、上の「trace の符号」である。
- **PSU(N) = SU(N)/Z_N への拡張**(v0.53.0。`SUNCenterFlux`。`reference/sunflux_reference.py` で確認。Mack–Petkova の center flux にあたる):
  link の上の元を、trace の偏角が (−π/N, π/N) に入る SU(N) の元に持ち上げ(行列式の N 乗根で割り、中心の元を掛ける。どの代表の行列から始めても同じ)、
  面ごとに、持ち上げた link の積の trace がどの扇形にあるかで z ∈ {0, …, N−1} を決める。N = 2 では上の `SO3CenterFlux` と一致する(6×6 の乱数の場)。
  N = 3 で確かめたこと:ゲージ変換で z は coboundary だけ変わる(mod 3)。方向 T = diag(1, 1, −2)/3(`e^{2πiT}` が中心の元 `e^{2πi/3}`)の一様な flux c で Σz = −c mod 3
  (符号は、4 つの角の和 = plaquette の角 + 2πn と置いた Villain の整数 n の符号で、z = n mod N)。4³ の乱数の link では Z₃ monopole が 43 個あり、charge の和は 0 mod 3。
  成り立つ条件:link と plaquette の trace が、扇形の境目(と 0)から離れていること。N ≥ 3 では、この持ち上げは 1 つの選び方であり、対数の主値による持ち上げとは違う。
- **O(r) → Pin⁺(r):一般の r と、向きづけ不可能な場合**(v0.54.0。`PinLift`、`StiefelWhitneyFlux`。`reference/pinflux_reference.py` で確認。同論文の (6)〜(15)):
  - gamma 行列は `γ_{2a−1} = Z…Z X 1…1`、`γ_{2a} = Z…Z Y 1…1`、r が奇数なら `γ_r = Z…Z`(大きさ 2^⌊r/2⌋)。
  - 持ち上げ:w ∈ O(r) に対し `s = (1 − det w)/2`、`q = w R₁^s`(R₁ は第 1 座標の鏡映)、`u(w) = u(q) γ₁^s`。
    u(q) は同論文では q の対数(角は (−π, π))の指数関数だが、ここでは対数を使わずに `S = Σ_I γ′_I γ_I⁻¹`(I は {1, …, r} の部分集合、`γ′_i = Σ_j γ_j q_ji`)を規格化して作る。
    S は γ と γ′ を絡める行列なので q の上の Spin(r) の元の定数倍で、その定数は `2^r tr(u⁻¹)/dim` である。同論文の持ち上げは trace が正
    (`dim × Π cos(θ/2)`)なので、S はその正の定数倍になる。r = 2〜6 の乱数の回転で、`u γ_i u⁻¹ = γ′_i`、trace が正、可換な平面の回転では同論文の指数関数に一致、`u(qᵀ) = u(q)⁻¹` を確かめた(10⁻¹⁵)。
  - cochain:link の上の s と、面の上の z(`W̃ = u(w₁) u(w₂) u(w₃)⁻¹ u(w₄)⁻¹` の trace の符号)。面のまわりの s の和が奇数だと z は決まらない(`$Failed`)。
  - 確かめたこと:r = 3 で回転だけなら、z は `SO3CenterFlux` と一致する。二次元トーラスの上の実の直線束の和(L₁、L₂ は 2 つの方向の Möbius の束)で、
    乱数の O(r) のゲージ変換(鏡映を含む)の後、Σz mod 2 は、L₁ が n₁ 個、L₂ が n₂ 個のとき n₁n₂ mod 2 になる
    (L₁ ⊕ L₂ で 1、L₁ ⊕ L₁ で 0、L₁ ⊕ L₂ ⊕ 自明で 1、L₁ ⊕ L₂ ⊕ L₁ で 0、L₁ ⊕ L₂ ⊕ L₁ ⊕ L₂ で 0)。
    **Whitney の和の式 `w₂(E ⊕ E′) = w₂(E) + w₂(E′) + w₁(E) w₁(E′)`** の、トーラスの上での現れである(w₁(L₁)² = w₁(L₂)² = 0、w₁(L₁) w₁(L₂) = 1)。
  - 成り立つ条件:q が固有値 −1 を持たないこと(持つと S = 0 になる)。ねじれた直線束の link は、そのままでは q = −1 を含むので、一般の位置へのゲージ変換の後で計算している(同論文も乱数のゲージ変換を勧めている)。
- **Z₂ monopole、「十分に細かい」の十分条件、W₃ の cochain**(v0.58.0。`PlaquetteAngle`、`StiefelWhitneyAdmissibleQ`、`CenterMonopoles`、`BocksteinCochain`。
  `reference/swmonopole_reference.py` で確認。同論文の II.D 節):同論文は、格子が十分に細かければ δz = 0(mod 2)で、z を値 0、1 の整数の cochain Z に持ち上げると
  δZ/2 が整数の cochain になり、その類が第 3 整 Stiefel–Whitney 類 W₃ である、と述べる。「十分に細かい」の条件は書いていない。ここでは、その十分条件を導いた(同論文にはない)。
  - **立方体の 6 つの面の恒等式**:link を Pin⁺(r) に持ち上げると、立方体の 6 つの面の loop W̃ を 1 つの角に運んだものは、適当な順に掛けると 1 になる
    (12 本の辺の自由群の恒等式。`P₁₂ · [U₂ P₁₃(x+2̂) U₂⁻¹] · P₂₃ · [U₃ P₁₂(x+3̂) U₃⁻¹]⁻¹ · P₁₃⁻¹ · [U₁ P₂₃(x+1̂) U₁⁻¹]⁻¹ = 1`)。
    `W̃ = (−1)^z u(W)`(u(W) は面の holonomy W ∈ SO(r) の、trace が正の持ち上げ)なので、`(−1)^{δz}` は 6 つの u(W) の積に等しい。
    したがって δz mod 2 は 6 つの holonomy だけで決まり、link の持ち上げの取り方にも、ゲージ変換にもよらない。
  - **条件**:W の回転面ごとの角を θ_a ∈ (−π, π) とする。1 つの面の中の角 t の回転の長さが |t| になるように規格化した Spin(r) の両側不変な計量で、
    u(W) は 1 から距離 `√(Σθ_a²)`、−1 は距離 2π にある。三角不等式から、6 つの距離の和が 2π より小さければ積は −1 になれず、δz = 0 である。
    `Θ(W) = 2 arcsin(√(r − tr W)/2)`(`PlaquetteAngle`)と置くと、`r − tr W ≤ 4` のとき `√(Σθ_a²) ≤ Θ(W)` である
    (`r − tr W = 4 Σ sin²(θ_a/2)` と、`t ↦ (2 arcsin √t)²` が凸で t = 0 で 0 になることから。1 つの面の中の回転では等号。
    `r − tr W > 4` の面では Θ = π と置く。そのような面があっても、残りの 5 つの距離の和が π より小さければ、その積の trace は正なので、下の結論は変わらない)。よって
    **立方体の 6 つの面の Θ の和が 2π より小さければ、その立方体に Z₂ monopole はない。とくに、すべての plaquette で `tr W > r − 1`(Θ < π/3)なら、どこにもない**
    (`StiefelWhitneyAdmissibleQ`)。行列式が −1 の holonomy は `tr W ≤ r − 2` なので、このとき δs = 0 でもあり、s と z がともに cocycle になる。
  - 1 つの軸のまわりの回転では、Θ は plaquette の角(−π から π に直したもの)の絶対値、z は Villain 形式の整数 n の mod 2 で、
    条件は U(1) の admissibility(`VillainAdmissibleQ` の π/3)と同じものになる。
  - **1 つの立方体については、これ以上よくならない**:立方体の底面のまわりの 4 本の link に角 5a/4、上面のまわりの 4 本に a/4 を置いた U(1) の場は、
    外向きの plaquette の角が上面と 4 つの側面で a、底面で −5a になる。π/5 < a < 2π/5 では底面の角が 2π − 5a に直り、monopole があって、
    6 つの角の和はちょうど 2π である(a = π/3 で 6 つとも π/3)。
  - `CenterMonopoles[z, n, dims]` は、δz が n を法として 0 でない立方体の一覧(Z_n monopole。n = 2 が上の Z₂ monopole)。
    `BocksteinCochain[z, n, dims]` は、z を値 0, …, n − 1 に持ち上げた Z についての δZ/n(n で割り切れない立方体があれば `$Failed`)で、n = 2 が同論文の W₃ の cochain である。
    **周期的な格子の上では、この cochain はいつも整数の cochain の coboundary である**(トーラスの整係数コホモロジーに torsion がないため)。
    三次元トーラスの上の和は 0 で、新しい不変量にはならない。値が 0 でない立方体は現れる(z = 1 の面の並び方による)。
    W₃ の類が自明でない例には、torsion のある複体(向きづけ不可能な多様体の三角形分割など)が要る。
  - 確かめたこと(参照実装):
    - 6 つの loop の積が 1 で、trace が正の持ち上げの積が `(−1)^{δz}` であること(r = 2〜5、192 個の立方体、10⁻¹²)。
    - 4³ の乱数の場(r = 2〜5、link の大きさを変えた 11 通り、704 個の立方体):Θ の和が 2π より小さい 379 個に monopole はない。
      monopole のある 52 個での和の最小は、r = 2 で 2π ちょうど、r = 3 で 1.37 × 2π、r = 4 で 1.59 × 2π。
    - 1 つの立方体の上の探索(monopole を保ったまま Θ の和を下げる乱数の歩み):r = 3 で 1.000004 × 2π、r = 4 で 1.0002 × 2π まで下がり、2π を下回らない。
    - 鏡映を含む O(r) のゲージ変換で、Θ は変わらず(10⁻¹⁴)、monopole のある立方体も変わらない(3³、r = 2、3、4)。
    - r = 2 の乱数の角(4³):Θ は plaquette の角の絶対値、δz = δn mod 2(δn = ±2 の立方体は z には現れない)。
    - 上の 1 つの立方体の場(3³。SO(3) でゲージ変換したものと、O(2) で鏡映を含むゲージ変換をしたもの):a = 0.05π、0.18π では monopole がなく(和は 10a)、
      a = 0.22π、1.001π/3 では、その立方体と下の立方体に monopole がある(和は 2π)。
    - なめらかな SO(3) の場(Θ の最大は 0.23π)を、大きな角のゲージ変換で動かしたもの:z = 1 の面が 16 枚あり、δz は偶数、δZ/2 は 4 つの立方体で ±1、和は 0。
  - 成り立つ条件と、確かめていないこと:これは十分条件で、必要条件ではない(乱数の場では、和が 2π を超えても monopole のない立方体が多い)。
    導出はここでのもので、著者による確認と、文献との照合はまだである(三角不等式から出る簡単な結果なので、既知かもしれない)。
    Wolfram Language のテストは、決めた格子と場の上の確認である(4 節の強さ 5)。r ≥ 4 では Θ は `√(Σθ_a²)` の上界で、等しくはない。
    PSU(N) の Z_N monopole についての同じ形の条件は導いていない(`SUNCenterFlux` の持ち上げは対数の主値ではないので、別の議論が要る)。
- **Whitney の和の式(cochain の段階)と、直和の順序**(v0.59.0。`WhitneySumLift`、`LiftedFlux`。`reference/whitney_reference.py` で確認。同論文の II.C 節、(21)〜(23)):
  同論文は、w ∈ O(r) と w′ ∈ O(r′) の直和を `ũ(w ⊕ w′) = u(w) u′(w′) ∈ Pin⁺(r + r′)` と持ち上げる
  (u は γ₁, …, γ_r で書いた持ち上げで、鏡映は γ₁。u′ は γ_{r+1}, …, γ_{r+r′} で書いたもので、鏡映は γ_{r+1})。
  2 つの因子は `u u′ = (−1)^{s s′} u′ u`((21))を満たし、三角形の上で、直和の 2-cochain は `z + z′ + s′∪s`((23))になる。
  - **立方格子の上の式**:面 (x; μ < ν) のまわりの link を a = (x, μ)、b = (x+μ̂, ν)、c = (x+ν̂, μ)、e = (x, ν) とし、loop を `ũ_a ũ_b ũ_c⁻¹ ũ_e⁻¹` とする。
    u′ の因子を右へ寄せるときの符号は、δs′ = 0 なら `(−1)^{s′_a s_b + s′_e s_c}` なので、`z̃ = z + z′ + s′_a s_b + s′_e s_c`(mod 2)。
    あとの 2 項は、立方格子の cup 積 `s′∪s`(5 節の規約)の mod 2 である。寄せたあとは 2 つの loop の積で、trace が正の代表どうしの積は trace が正なので、
    **この等式はすべての面で成り立ち、面が小さいことは要らない**(要るのは δs = δs′ = 0 と、ブロックごとに持ち上げが決まること)。
  - **直和の順序と ∪₁**:2 つの場を逆の順に置くと、同じ式から `z + z′ + s∪s′` になる。持ち上げは link ごとに `(−1)^{s s′}` だけ違い((21))、
    link の上の積 s s′ は、1-cochain の ∪₁ 積 `s∪₁s′` の mod 2 である。したがって 2 つの cochain の差は `δ(s∪₁s′) = s′∪s + s∪s′`(mod 2。s、s′ が閉じているときの 5 節の恒等式)になる。
    同論文の脚注 7 は、この持ち上げが転置と両立せず、branching structure に依ることを述べている。**cochain の言葉では、これは「cup 積は ∪₁ を除いてしか可換でない」ことにあたる**
    (E∞ のホモトピーの最初のもの)。既知の構成の整理であって、新しい予言ではない。
  - `LiftedFlux[lifts, dims]` は、すでに持ち上げた link の変数(ユニタリ行列)から、面のまわりの積の trace の符号で z を作る。`LiftedFlux[Map[PinLift, links], dims]` は `StiefelWhitneyFlux` の z である。
    持ち上げに符号 `(−1)^η` を掛けると、z は δη だけ変わる(同論文の II.B 節)。trace が 0 の面(Pin⁺ の元で、面のまわりの鏡映の数が奇数のとき)があれば `$Failed`。
    `WhitneySumLift[w, w′]` は上の ũ である。`Det w′ = −1` のブロック対角な行列にも定義される(`PinLift` は、鏡映を除いたあとに固有値 −1 が残るので、そこでは使えない)。
    r、r′ は 1 以上で、r = r′ = 1(2 つの直線束)では `ũ = γ₁^s γ₂^{s′}`、`z̃ = s′∪s` である。
  - 確かめたこと(参照実装。どれも面ごとの、2 を法とした整数の等式):
    - `ũ γ_i ũ⁻¹ = (−1)^{s+s′} Σ_j γ_j (w ⊕ w′)_{ji}` と (21)(r、r′ = 1、2、3 の 54 組、10⁻¹⁵)。
    - 鏡映を含むゲージ変換をし、s、s′ をねじった乱数の場(4×4 と 3³、r、r′ = 1、2、3 の 9 通り、339 面):`z̃ = z + z′ + s′∪s`、逆の順で `z + z′ + s∪s′`、
      2 つの差が `δ(s s′)`、乱数の符号 η を掛けると δη。
    - O(r + r′) の一般のゲージ変換 g(鏡映を含む)の後の、同論文の持ち上げ(`PinLift`)による z は `z̃ + δη` に等しい
      (η は link ごとの、`u(g) ũ u(g′)⁻¹` との符号の違い。同論文の (18)、(19)。4×4 と 3³ の 3 通り)。
    - 2 つの Möbius の束(r = r′ = 1、4×4):z̃ は角の 1 面だけで 1(v0.54.0 で、ゲージ変換の後の和として見た w₁w₁′ = 1 と同じ)。
  - Wolfram Language のテスト:4×4 の O(2) の場 2 つ(1、2 方向にねじったもの)と、3³ の O(3) と O(2) の場(1、3 方向)で、上の 3 つの等式を
    `CochainEqualQ[…, Modulus -> 2]` と `Cup`、`HigherCup[1]` で確かめる。2 つの順で z̃ が違う面は 12 と 16、Σz̃ は 7 と 35
    (4×4 では Σz = Σz′ = 0 で、Σz̃ が奇数であることが w₂(E ⊕ E′) = w₁(E) w₁(E′) = 1 にあたる)。
  - 成り立つ条件と、確かめていないこと:s、s′ が閉じていて、ブロックごとの link と面の持ち上げが決まること(固有値 −1 から離れていること)。
    立方格子の上の式は、同論文の三角形の上の導出をここで移したものである。単体の上の式 (22)、(23) そのものとの比較と、branching structure を変えた比較は、次の項(v0.60.0)にある。
- **単体の上の式と、branching structure**(v0.60.0。`SimplexLiftedFlux`、`SimplexStiefelWhitneyFlux`。`reference/simplexflux_reference.py` で確認。同論文の II.B、II.C、II.E 節、(11)〜(15)、(22)〜(25)):
  同論文の構成は、branching structure(頂点の順序)のある三角形分割の上のものである。辺 i < j の上に `w_ij ∈ O(r)` を置き、三角形 0 < 1 < 2 の上で、
  `W̃_012 = u(w_01) u(w_12) u(w_02)⁻¹` の trace の符号から z を決める((14)、(15))。これを、Simplicial の層の cochain(`SimplexValue` で値を取る `Cochain[2, f]`)として作る(NonAbelian の層の依存は Lattice だけのままで、値を取るときに Simplicial の層が要る)。
  `SimplexStiefelWhitneyFlux[links]` は `{s, z}`、`SimplexLiftedFlux[lifts]` は、すでに持ち上げた辺の変数からの z である。辺がないか、trace が 0 の三角形(まわりの鏡映の数が奇数のとき)では、値は `Indeterminate`。
  - **(23) は、単体の上でそのまま成り立つ**:持ち上げ `ũ = u u′` で、`z̃_012 = z_012 + z′_012 + s′_01 s_12`(mod 2)。最後の項は、単体の cup 積 `s′∪s` である。
    逆の順では `z + z′ + s∪s′` で、差は `δ(s∪₁s′)`(単体の ∪₁ は、辺の上では積 s s′)。v0.59.0 の立方格子の式と同じ形で、要るのも、三角形の上で δs = δs′ = 0 であることだけである。
  - **branching structure**:`u(wᵀ) = u(w)⁻¹`((11))なので、頂点の順序を変えても(向きが逆になった辺には転置を置く)、u による z は、対応する三角形の上で同じ値である。
    直和の持ち上げは `ũ(wᵀ) = (−1)^{s s′} ũ(w)⁻¹`(脚注 7)なので、z̃ は、三角形の 3 辺のうち向きが逆になったものの上の、s s′ の和だけ変わる(mod 2)。
    順序をすべて逆にすると、変化は 3 辺の和 `δ(s∪₁s′)` で、直和の順序を入れ替えたときの差と同じになる。
  - **面と 2 つの三角形**:立方格子の面(頂点 0 = x、1 = x+μ̂、2 = x+ν̂、3 = x+μ̂+ν̂、μ < ν)を対角線 03 で切り、対角線の上に、01 と 13 の持ち上げの積(またはその −1 倍)を置く。
    すると `W̃_□ = W̃_013 W̃_023⁻¹` で、`W̃_013 = ±1` なので、`z_□ = z_013 + z_023`(mod 2)が、符号の取り方に依らずに成り立つ。立方格子の cup 積 `s′∪s` も、2 つの三角形の上の単体の cup 積の和である。
    同論文の「三角形以外の分割でも同じように定義できる」((24)、(25))は、この場合にはこの等式である。**対角線に別の変数を置いた三角形分割との比較ではない**(その場合の等式には、holonomy が 1 に近いという条件が要る。ここでは調べていない)。
  - **四面体と monopole**:四面体 0123 の 4 つの面の持ち上げた loop は、`(u_01 W̃_123 u_01⁻¹) W̃_013 = W̃_012 W̃_023` を満たす。
    したがって v0.58.0 の議論(Spin(r) の上の距離の三角不等式)がそのまま使えて、4 つの面の `Θ = 2 arcsin(√(r − tr W)/2)` の和が 2π より小さい四面体では、δz = 0(mod 2)である。
    とくに、どの面も Θ < π/2(`tr W > r − 2`)なら monopole はない(立方体では 6 つの面で、Θ < π/3、`tr W > r − 1` だった)。
  - 確かめたこと(参照実装。行列は浮動小数点で、比べるのは mod 2 の整数):
    - `u(wᵀ) = u(w)⁻¹` と `ũ(wᵀ) = (−1)^{s s′} ũ(w)⁻¹`(r、r′ = 1、2、3 の 54 組、10⁻¹⁵)。
    - 5 つの頂点の上のすべての単体からなる複体(1 つの 4 単体。辺 10、三角形 10、四面体 5)の上の、鏡映を含む乱数の辺の変数(r、r′ の 7 通り):
      (23)、逆の順、2 つの差が `δ(s s′)`。120 通りの頂点の順序のすべてで、z は変わらず、z̃ は向きが逆になった辺の上の s s′ の和だけ変わる。
    - v0.59.0 の場の面(4×4 の 48 面と、3³ の 243 面)を対角線で切ったもの:`z_□ = z_013 + z_023`(対角線の符号の両方で。u と ũ のどちらでも)と、cup 積の和。
    - 四面体:乱数の辺の変数(r = 2、3、4、回転の大きさ 3 通りずつ、四面体 540 個)のうち、Θ の和が 2π より小さい 269 個に、δz が奇数のものはない。
      δz が奇数の四面体での和の最小は、2π の 1.000 倍(r = 2)、1.138 倍(r = 3)、1.363 倍(r = 4)。
  - Wolfram Language のテスト:5 つの頂点の上の O(2) の場 2 つ(頂点 1、4 と、頂点 1、2 に鏡映を置いたもの)で、10 個の三角形の上の z、z′、z̃ の値と、上の 3 つの等式
    (`SimplexValue` と、単体の `Cup`、`HigherCup[1]`、`Coboundary`)。頂点を 3, 0, 4, 1, 2 と付け替えると、z は同じで、z̃ は 6 個の三角形で変わり、変化は向きが逆の辺の上の和に一致する。
    5 つの四面体の上で δz̃ は偶数。もう 1 つのテストは、2×2 の格子の 4 つの面で、`LiftedFlux` の値と、対角線で切った 2 つの三角形の上の `SimplexLiftedFlux` の値の和を比べる。
  - 成り立つ条件と、確かめていないこと:
    - ここで使った複体は 1 つの 4 単体で、可縮なので、類はどれも自明である。確かめたのは cochain の段階の等式である。三角形分割した閉じた面の上の、w₂ が自明でない例は、次の項(v0.61.0)にある。
    - 面と三角形の比較は、対角線の持ち上げを 2 本の link の持ち上げの積に取った場合だけである。
    - 四面体の条件は、立方体のときの議論を移したもので、参照実装の乱数の場で確かめただけである(テストにはない。立方体の条件と同じく、文献との照合は未)。
    - `SimplexStiefelWhitneyFlux` は δs = 0 を調べない。
- **閉じた面の上の w₁、w₂**(v0.61.0。新しい関数はなく、テストと参照実装だけ。`reference/surface_reference.py` で確認。同論文の II.B〜II.D 節):
  同論文は、s と z の類が束の w₁、w₂ である、と述べる。これを、w₂ が位相から分かっている束で確かめる。
  面の上ではどの 2-cochain も閉じていて、ℤ₂ 係数の類は、すべての三角形の上の和(mod 2)で決まる。
  - 面:四面体の境界(S²)、6 つの頂点の RP²(辺 15、三角形 10)、7 つの頂点のトーラス(辺 21、三角形 14)。頂点に順序を付ける。RP² は向きづけできない。
  - **直線束の和**:閉じた 1-cochain `s_1, …, s_r` から、辺の変数 `g_i diag((−1)^{s_1}, …, (−1)^{s_r}) g_jᵀ`(g_i は一般の O(r) の元)を作る。holonomy はすべて 1 である。
    このとき s の類は `s_1 + … + s_r` の類で、z の和は `Σ_{k<l} ⟨s_k∪s_l⟩` になる(Whitney の和の式 `w₂ = Σ_{k<l} x_k x_l`。⟨ ⟩ は、単体の cup 積の、すべての三角形の上の和)。
    RP² の自明でない直線束 L(類 a、`⟨a∪a⟩ = 1`)では、(w₁, w₂) は L⊕1 で (a, 0)、L⊕L で (0, 1)、3L で (a, 1)、4L で (0, 0) である。
    **L⊕L は、向きづけできるが自明でない平面束**で、w₁ = 0、w₂ ≠ 0 の例になっている。トーラスではどの類も x∪x = 0 なので、周期的な立方格子の上にこの例はない。
    トーラスでは、基底 a、b について L_a⊕L_b が 1、L_a⊕L_a が 0。
  - **SO(2) と U(1)**:角度 `t_ij ∈ (−π, π)` の回転を辺に置く。`t_01 + t_12 − t_02 = F + 2πn`(F ∈ (−π, π))の整数 n について、どの三角形でも `z = n mod 2` である(持ち上げは角度を半分にする)。
    向きづけた面では、三角形の符号 ε で `c = Σ ε F / 2π = −Σ ε n` が整数(格子の場の第 1 Chern 数)になり、z の和は c mod 2 である(`w₂ = c₁ mod 2`)。
    段階 1 の整数 n と、段階 2 の z の関係の単体版である(立方格子の上では v0.52.0 で、1 つの軸のまわりの回転について確かめた)。
    四面体の境界では、z の和は四面体の上の δz なので、v0.58.0、v0.60.0 の Z₂ monopole は、r = 2 では U(1) の monopole の偶奇である。
  - **変形**:辺の変数を連続に変えるとき、z の和が変わるのは、どれかの三角形の holonomy が固有値 −1 を通るとき(持ち上げた loop の trace が 0 になるとき)だけである。
  - **Bockstein**:値 0、1 を整数と見た cocycle x では、どの三角形でも `δx/2 = x∪x` である(x の Bockstein の mod 2 は x の 2 乗)。RP² の a では、この類は自明でない。
    w₁ の Bockstein であって、W₃ = β w₂ の例ではない(それには 3 次元の複体が要る)。
  - 確かめたこと(参照実装。予想を先に書いてから計算した。行列は浮動小数点で、比べるのは整数):
    - 3 つの複体が閉じた面であること(どの辺も 2 つの三角形に入り、頂点の link は 1 つの輪)、Euler 数 2、1、0、向きづけできるかどうか、`dim H¹(ℤ₂)` = 0、1、2。
    - cup 積の和が類だけで決まること(cocycle の対のすべて。RP² で 4096 組、トーラスで 65536 組)。RP² で ⟨a∪a⟩ = 1、トーラスで ⟨a∪a⟩ = ⟨b∪b⟩ = 0、⟨a∪b⟩ = ⟨b∪a⟩ = 1。
    - 直線束の和:r = 2、3、4 の、類の組み合わせのすべて(320 個の場。cocycle の代表元とゲージ変換は乱数)で、s の類と z の和が上のとおり。
      もう 1 度ゲージ変換した後の和と、頂点の順序を乱数で変えた後の z(対応する三角形ごと)も同じ。
    - 変形:20 本の道(RP² とトーラス、r = 2、3。回転の角度を 0 から 1.8 まで 120 歩)で、z の和が変わった 37 歩のすべてで、その前後に Θ が π の 0.995 倍以上の三角形がある。
      角度が 0.6 までは、どの道でも和は変わらない。
    - SO(2):乱数の角度の 1800 個の場(3 つの面)で、どの三角形でも z = n mod 2。向きづけた面では c が整数で、z の和 = c mod 2(c は S² で −1 から 1、トーラスで −3 から 4)。RP² では和は 0 と 1 の両方を取る。
  - Wolfram Language のテスト:RP² の上の、O(2) の 3 つの束(1⊕1、L⊕1、L⊕L)と O(3) の 3 つの束(L⊕1⊕1、L⊕L⊕1、3L)で、z の和と、可縮でない loop 0-1-2 の上の s の和。
    L⊕L と 3L の z の値、頂点を付け替えた後の z、⟨a∪a⟩ = 1。トーラスの上の 5 つの束の z の和と cup 積の表、Chern 数が 1 と 2 の SO(2) の場での z、n、c。
  - 成り立つ条件と、確かめていないこと:
    - この項の束は、直線束の和と SO(2) の場だけである。直線束の和に分かれない束(S² の上の SO(3) の束、接束など)は、下の「直線束の和に分かれない束」(v0.64.0)。
    - 面は、3 つの小さい三角形分割だけである。3 次元以上の複体の上の w₂、W₃ はまだ。
    - 直線束の和で z の和が `Σ ⟨s_k∪s_l⟩` になること自体は、v0.59.0、v0.60.0 で確かめた cochain の段階の式とゲージ変換の式から出る。
      ここで新しく位相と比べているのは、s の類、cup 積の和の値(RP² で a∪a ≠ 0)、SO(2) の場の Chern 数である。
- **バンド模型の w₂**(v0.62.0。`OccupiedFrame`、`OverlapLink`、`BandLinks`。`reference/band_reference.py` で確認。同論文の III 節、(4)、(26)〜(31)、IV 節):
  同論文の応用は、実対称な(PT 対称な)Hamiltonian `H_k` の、下から r 本のバンドの w₂ である。Brillouin zone のトーラスを mesh `k = 2πx/L` に切り、各点で下から r 本の固有ベクトルの実の frame `Φ`(N×r)を取る。
  隣り合う点の重なり `w̃ = Φ_xᵀ Φ_{x+μ̂}` を特異値分解で正規化して `w ∈ O(r)` を作り((4))、あとはこの節のこれまでの s、z をそのまま使う。ν は、z の面の上の和(mod 2)である。
  `BandLinks[h, r, dims]` がこの link の Association を返し、`StiefelWhitneyFlux[BandLinks[h, r, dims], dims]` が `{s, z}` になる。
  - **frame の決め方**:固有ベクトルの選び方(符号と、縮退した準位の中の基底)は O(r) のゲージ変換にあたり、計算機や線形代数のライブラリに依る。
    `BandLinks` は、決まった N×r の行列 T(trial vectors)で frame を固定する:`Φ = Φ₀ polar(Φ₀ᵀ T) = P T (Tᵀ P T)^(−1/2)`(P は下から r 本への射影、polar は直交する極分解の因子)。
    これは固有ベクトルの選び方に依らないので、s と z は cochain として再現できる。T を変えることはゲージ変換で、ν と、cycle の上の s の和は変わらない。
    同論文は乱数のゲージ変換を掛けていて、ゲージを固定しない方法として述べている。ここで固定するのは、結果を再現できるようにするためと、
    ブロック対角な模型で、持ち上げが決まらない場所(固有値 −1)に厳密に当たるのを避けるためである。
  - **(4) の正規化**:重なりの特異値分解 `w̃ = U Σ Vᵀ` から `w = U Vᵀ`。これは `tr(wᵀ w̃)` を O(r) の上で最大にする元で、`wᵀ w̃` は対称で正である。
    同論文の IV 節の「重み `tr(Φ_v w Φ_{v′}ᵀ)` の鞍点が (4) を与える」は、この最大のことである。
  - 確かめたこと(参照実装。予想を先に書いてから計算した。固有値は自前の Jacobi 法、極分解もそこから作る。比べるのは整数):
    - **(27)、(28)**:`H_k = sin k_x σ_x⊗σ_0 + sin k_y σ_y⊗σ_y + (m − cos k_x − cos k_y) σ_z⊗σ_0`、r = 2。
      m の 16 個の値(−3 から 3。転移 m = 0、±2 のそばの ±0.1、±1.9、±2.1 を含む)と L = 4、6、8、12 のすべてで、ν は 0 < |m| < 2 で 1、ほかで 0。
      s の和は 2 つの cycle とも 0(w₁ = 0)。site ごとに違う T でも同じ値(L = 6、8)。
    - **ν を使わない別の計算**:`H_k` は `1⊗σ_y` と可換で、その固有空間の上では 2 バンドの模型 `d·σ`、`d = (sin k_x, ± sin k_y, m − cos k_x − cos k_y)` になる。
      (27) の実の束は、その下のバンドの複素直線束を実の束と見たものなので、Euler 数は Chern 数 C に(符号を除いて)等しく、ν = C mod 2 である。
      C を U(1) の link 変数(複素数。持ち上げを使わない)から計算すると、0 < m < 2 で +1、−2 < m < 0 で −1、ほかで 0(`sin k_y` の符号を変えると反転する)で、16 個の m のすべてで ν = C mod 2。
      実の側でも、frame を向きづけると(w₁ = 0 なのでできる)link は SO(2) に入り、どの面でも z = n mod 2 で、`|Σ F / 2π| = |C|` になる(L = 12)。
    - 8×8 の模型 `H_k ⊕ (σ_z⊗σ_0)` に実対称な摂動を足したもの(r = 4、L = 12):摂動の強さ 0.4 まで(gap は開いている)、m = ±1 で ν = 1、m = ±3 で ν = 0。
      摂動は、決まった 1 つの行列と、k に依る乱数の行列の 2 通り。
    - **(29)〜(31)**:`H^(x)(m_x) ⊕ H^(y)(m_y)`、`H^(x)(m) = sin k_x σ_x + (m − cos k_x) σ_z`、r = 2、L = 4、6、8、12。
      16 個の (m_x, m_y) で、k_x の cycle の上の s の和は |m_x| < 1 のとき 1、k_y の cycle の上の和は |m_y| < 1 のとき 1、ν はその積(Whitney の和の式)。片方だけ(r = 1)でも s の和は同じ。
    - **mesh の細かさ**(模型 (27)):L = 2 では、0 < |m| < 2 で link が作れない(k = 0 と π の frame が直交する)。
      L = 3 では、16 個の m のうち m = −1.9、−1.5 で ν が (28) と違い、m = −1 では面の holonomy が固有値 −1 に当たって z が決まらず(値は丸めで決まる。`PlaquetteAngle` が π になることで分かる)、m = 0.5 では 2 本の link で frame が直交して link が作れない。
      L = 4、6、8、12 では、16 個の m のすべてで (28) のとおり。
    - 正規化:乱数の行列 178 個で、`w = U Vᵀ` が直交、`wᵀ w̃` が対称で正、`tr(wᵀ w̃)` が特異値の和。O(r) のほかの元 3560 個で `tr` がそれを超えない。
  - Wolfram Language のテスト:`NonAbelian-band-frames`(1 点の frame が射影 `(1 − H/E)/2` を張ること、T で固定した frame と link の数値、正規化の性質、結果が出ない 3 つの場合)、
    `NonAbelian-band-model`(模型 (27) の 6×6 の mesh で m = −3、−1、1、3 の ν と s の和、別の T、m = 2 で `$Failed`、4×4 の z、摂動つきの 8×8 の模型)、
    `NonAbelian-band-whitney`((29)〜(31) の 5 つの (m_x, m_y)、4×4 の z、r = 1 の s の和)。
  - 成り立つ条件と、確かめていないこと:
    - 等級:(28)、(31) の値の再現は B(同論文の数値の再現。固有値、正規化、持ち上げは別の実装)。Chern 数との一致と、(29)〜(31) の s の和は A(ν や z を使わない計算、巻きつき数から分かる値)。
    - 同論文は mesh の大きさを書いていない。この版では、**正しい値が出るための条件は分かっていなかった**(模型 (27) と (29)〜(31) については v0.66.0 で分かった。下の「バンド模型の mesh の条件」。L = 4、m = ±1.9 では Θ が π の 0.44 倍の面があるが値は正しく、L = 3、m = −1.9 では 0.32 倍でも違う)。L = 3 の結果は、同論文との食い違いではない。
    - 同論文の「乱数の 8×8 の実対称行列」の摂動は、大きさと k への依り方が書かれていないので、ここでの摂動は同じものではない。
    - 模型は、2 次元の上の 3 つの族だけである。3 次元の模型(nodal line など)と、ほかの対称性のある模型はまだ。
    - `BandLinks` の既定の T は、式 `sin(1 + 2.3 i + 1.3 j + 2.23 i j)` で決めた行列である。T に対して frame が特異に近い点では条件が悪くなる(テストの場では、`Φ₀ᵀ T` の特異値の比は 0.01 以上)。特異なら `$Failed` を返す。
    - IV 節の重み (32) そのもの(スピンの模型の分配関数)は計算していない。確かめたのは、link の重みの最大が (4) であることだけである。
- **直線束の和に分かれない束**(v0.64.0。新しい関数はない。`reference/tangent_reference.py` で確認。同論文の II.A 節と III 節の作り方を、球面と射影平面の三角形分割の上で使う):
  これまでの例は、直線束の和、SO(2) の場、Brillouin zone のトーラスの上のバンドだった。ここでは、三角形分割の各頂点に射影 `P_v`(実対称な N×N の行列)を置き、その像を fiber とする束を調べる。
  手順はバンド模型と同じで、mesh の代わりに三角形分割を使う:frame は `OccupiedFrame[-P_v, r, T]`(`−P_v` の下から r 本の固有ベクトルが像を張る)、辺の link は `OverlapLink`、s と z は `SimplexStiefelWhitneyFlux`。
  - **S² の接束**(`P_v = 1 − p pᵀ`、p は頂点の位置ベクトル。r = 2、N = 3):w₁ = w₂ = 0 だが、束は自明でない(Euler 数 2)。S² の上の直線束はすべて自明なので、直線束の和ではない。
    正二十面体(12 頂点)とその細分(42 頂点)で、z の和は 0。frame を向きづけると(s が coboundary なのでできる)link は SO(2) に入り、どの三角形でも z = n mod 2 で、`Σ ε F / 2π = ±2`(符号は向きの選び方で決まる)。
    s と z だけでは自明な束と区別できない。区別するのは、向きづけた場の整数 n の和である。
  - **スピン 1/2 の状態の束**(`(1 + p·σ)/2` の像を、C² = R⁴ の中の実の平面と見る。r = 2、N = 4):z の和は 1、向きづけた後の `Σ ε F / 2π = ±1`。
    U(1) の link 変数(複素数。持ち上げを使わない)から計算した Chern 数は +1 で、w₂ = c₁ mod 2 のとおり。四面体、八面体、正二十面体、その細分の 4 つで同じ。
    自明な直線を足して r = 3 にし、頂点ごとに O(3) の元を掛けた場でも、z の和は 1。S² の上の SO(3) の束は 2 つ(π₁(SO(3)) = ℤ₂)で、これは自明でない方である。
  - **RP²**(正二十面体を対蹠点で割った 6 頂点の三角形分割と、細分を割った 21 頂点のもの。頂点ごとに、R³ の原点を通る直線 `l_v` がある):
    - L(直線の束、r = 1):重なりの符号から作った s は閉じていて、coboundary でない(w₁(L) = a)。
    - E(`l_v` に直交する平面、r = 2):s は類 a、z の和は 1。E ⊕ L = R³ なので w(E) = 1 + a + a² で、これは `(1 + xa)(1 + ya)` の形に書けない(x + y = 1、xy = 1 は ℤ₂ に解がない)。E は直線束の和ではない。
    - 接束 L⊗E(E の link に L の符号を掛ける):z の和は 1(RP² の Euler 数 1 の偶奇)。
    - E ⊕ L(直和の持ち上げ `WhitneySumLift`):どの三角形でも `z̃ = z_E + s_L∪s_E`((23) で z_L = 0)で、和は 0。E と L の frame を並べた R³ の frame の link は純ゲージで、s は coboundary、z の和は 0。
  - **三角形分割の細かさ**(接束):隣り合う頂点の位置ベクトルの角を θ とすると、向きをそろえた frame の重なりは `diag(1, cos θ)` で、特異値は 1 と |cos θ|、行列式は cos θ である。
    θ > π/2 では、正規化した link が外向きの向きを逆にする。四面体(cos θ = −1/3)では、4 つの三角形のすべてで holonomy の行列式が −1 になり、**s が閉じない**(δs ≠ 0)。八面体(θ = π/2)では重なりが特異で、link が作れない。
    正二十面体(cos θ = 1/√5)と細分では上のとおり。スピン 1/2 の束では重なりが `cos(θ/2)` 掛ける回転なので、四面体(Θ の最大は π の 0.5 倍)でも上の値が出る。
  - 確かめたこと(参照実装。予想を先に書いてから計算した。固有値と極分解は `band_reference.py` の自前のもの。比べるのは整数):上の値のすべてを、決まった T と、頂点ごとに乱数の T の 2 通りで。
    z の和と s の類は T に依らない(`Σ ε F / 2π` は符号だけが変わる)。重なりの最小の特異値は、|cos θ|、`cos(θ/2)` の最小と一致する(四面体 0.333、0.577、八面体 0、0.707、正二十面体 0.447、0.851)。
  - Wolfram Language のテスト:`NonAbelian-projector-sphere`(正二十面体の上の、接束の z と和、スピン 1/2 の束の z と和、r = 3 にした場の和)、
    `NonAbelian-projector-projective-plane`(6 頂点の RP² の上の、L の s の loop 0-1-2 の上の和、E の z と和と s の和、L⊗E の和、E ⊕ L の z̃ と `s_L∪s_E`、R³ の frame の和)。
  - 成り立つ条件と、確かめていないこと:
    - 等級:期待する値は位相から来る(S² の Euler 数、スピン 1/2 の束の Chern 数、E ⊕ L が自明なこと、RP² の接束の類)ので A。強さは 5(決めた三角形分割と場)。同論文にこれらの例はない(同論文の例はバンド模型)。
    - 面は S² と RP² だけで、三角形分割は正二十面体から作った対称性の高いものである。一般の三角形分割で正しい値が出るための条件は分かっていない(θ < π/2 は、接束のこの作り方での必要条件にすぎない)。
    - r = 3 の例は、(複素直線束)⊕(自明な直線)にゲージ変換を掛けたものである。3 次元以上の複体の上の束と、構造群が SO(2) や O(1) の積に落ちない r ≥ 3 の束はまだ。
    - frame は 1 つの決まった行列 T(`sin(0.4 + 0.4 i + 0.7 j + 1.7 i j)`)で固定している。テストの場では、frame の固定、重なり、持ち上げ、三角形の trace の余裕はどれも 0.07 以上である。T に対して frame が特異に近い頂点があると、条件が悪くなる。
- **link は測地線に沿った平行移動で、Θ は面積**(v0.65.0。新しい関数はない。`reference/geodesic_reference.py` で確認):
  上の S² の 2 つの束で、(4) で正規化した link が何を計算しているかを調べた。三角形の Θ は、回転 `w₀₁ w₁₂ w₀₂⁻¹` の角である。
  - **link**:角 θ だけ離れた 2 点の間の接束の link は、θ < π/2 なら、大円の短い弧に沿った球面の平行移動(Levi-Civita 接続)を 2 つの frame で書いたものに等しい。θ > π/2 なら、それに弧の方向の鏡映が掛かる。
    スピン 1/2 の状態の束の link は、θ < π のどこでも、弧に沿った Berry 接続の平行移動に等しい(重なりの位相)。どちらも、弧をいくつかに切って link を掛け合わせても同じ行列になる。
  - **Θ**:立体角 A の三角形で、接束は Θ = A(3 辺とも θ < π/2 のとき)、スピン 1/2 の束は Θ = A/2(どの三角形でも)。Θ は、曲率(接束は 1、スピン 1/2 の束は 1/2)を三角形の上で積分したものである。
    三角形分割した球面の上の和は 4π と 2π で、Euler 数 2 と Chern 数 1 にあたる(Gauss–Bonnet の定理の、格子の上の形)。
  - **細かさの条件**(この 2 つの束について):球面の上の点の凸包の境界を三角形分割とする。中心への射影の写像度は、原点が中にあれば 1、外にあれば 0。
    - 接束の s は c +(coboundary)である。c は、θ > π/2 の辺の上で 1 の 1-cochain。よって s が閉じるのは、どの三角形も θ > π/2 の辺を偶数本もつとき、そのときに限る(四面体は 3 本)。
    - θ > π/2 の辺がなければ、`Σ ε F / 2π = ±2 ×(写像度)`、z の和は 0。この作り方で接束の正しい値が出るための条件は「すべての辺で θ < π/2」である。
    - スピン 1/2 の束は、どの凸包でも、Chern 数が ±(写像度)、z の和がその偶奇になる。原点が外にあるときの 0 は、写像度 0 の写像で引き戻した束(自明)の値である。
  - 確かめたこと(参照実装。予想を先に書いてから計算した。4 秒):
    - 2 点:292 組(θ < π/2 が 142、θ > π/2 が 150)で、link と平行移動(鏡映つきを含む)の差と、弧を 7 つに切った積との差は 10⁻¹² 以下。
    - 三角形:365 個(3 辺とも θ < π/2 は 51 個)で、|Θ − A|、|2Θ − A| は 10⁻¹³ 以下。
    - 凸包:一様な乱数の点 6、8、12、20、30 個の 380 個と、半径 0.6 の cap の中の 8 点(原点が外)の 30 個で、上の 3 つの項目のすべて。
    - **数えたこと**(強さ 6。予想はしていない):一様な乱数の点では、θ > π/2 の辺がない凸包は、6、8、12 点の 310 個で 0 個、20 点の 39 個で 2 個、30 点の 20 個で 5 個(cos θ が 0 に近い辺のある 11 個は除いた)。
      s が閉じない凸包が大半である(369 個のうち 337 個)。θ > π/2 の辺があって s が閉じた 25 個では、`Σ ε F / 2π` はどれも 0 だった(原点が中にあるものでは、正しい値 2 と違う。理由は調べていない)。
  - Wolfram Language のテスト:`NonAbelian-geodesic-transport`(4 点。link と平行移動の一致、θ > π/2 での行列式の符号、三角形の Θ と立体角)、
    `NonAbelian-geodesic-area`(頂点を動かして対称性をなくした正二十面体。三角形ごとの Θ と立体角の一致、和が 4π と 2π)。
  - 成り立つ条件と、確かめていないこと:
    - 等級:立体角は 3 つのベクトルから別の式(`tan(A/2) = |p·(q×r)| / (1 + p·q + q·r + r·p)`)で計算し、平行移動は回転行列から作るので A。強さは 5(数えたことは 6)。
    - どれも既知の事実から出ることで、新しい結果ではない(接束の重なりは弧にそろえた frame で `diag(1, cos θ)`、複素直線束の重なりの位相は測地線に沿った平行移動、測地三角形の holonomy は面積)。ここでは数値で確かめた。
    - (v0.67.0 で追記)スピン 1/2 の束については、同論文の IV 節と Fig. 2 が同じことを述べている:鞍点の link `u_v† u_v′ / |u_v† u_v′|` は Bloch 球面の上の測地線による内挿を表し、Fukui–Hatsugai–Suzuki の方法に帰着する。
      v0.65.0 では、この記述を見落としていた。上の確認は、その記述を数値で確かめたことにあたる(接束の例と、θ > π/2 での鏡映は、同論文にない)。
    - link が平行移動に**等しい**のは、この 2 つの束の性質である。一般の射影の束では、正規化した重なりは平行移動の近似で、細かさの条件はこの形では書けない。
    - 乱数の点の数え上げは、標本が 20〜120 個で、割合の誤差は大きい。三角形分割は凸包だけである。
    - バンド模型の mesh の条件(L = 3 で違う値が出る理由)は、次の項(v0.66.0)。
- **バンド模型の mesh の条件**(v0.66.0。新しい関数はない。`reference/meshcondition_reference.py` で確認。同論文の (27)〜(31)):
  v0.62.0 で、模型 (27) は 3×3 の mesh で (28) と違う値を出した。その理由と、正しい値が出る条件を、同論文の 2 つの族について調べた。
  - **面の位相は立体角の半分**:(27) は、`1⊗σ_y` の固有空間の上で 2 バンドの模型 `d·σ`、`d = (sin k_x, ± sin k_y, m − cos k_x − cos k_y)` である。下のバンドの状態は、Bloch 球面の点 `n = −d/|d|` の向きのスピン 1/2 の状態である。
    上の項のとおり、link は大円の弧に沿った平行移動なので、U(1) の link の面の loop の位相 F((−π, π] に取る)は、4 つの角の n を測地線で結んだ四角形(2 つの測地三角形)の符号つきの立体角の半分に、2π の整数倍を除いて等しい。
    mesh の上の数 `C_L = Σ F / 2π` は、Fukui–Hatsugai–Suzuki(J. Phys. Soc. Jpn. 74 (2005) 1674、arXiv:cond-mat/0503172)の方法の Chern 数である。C は、下のバンドの Chern 数(n の写像度)とする。
  - **C_L が変わる場所**:m を動かしたとき C_L が変わりうるのは、(a) mesh の点で gap が閉じる、(b) 隣り合う 2 点の n が対蹠点になる(link が作れない)、(c) 面の loop が −1 になる(Θ = π)ときだけである。
    模型 (27) では、`c = cos(π/L)` として:
    - **L が奇数**:C_L が変わるのは、m = −2c((c)。(π, π) を囲む面の 4 つの n が赤道に並ぶ)、m = 1 − c((b)。(π, 0) と (0, π) を通る 2 本の link)、m = 2((a)。k = 0)の 3 か所だけである。
      C_L が C と違うのは、−2 < m < −2c(0 になる。**ν が違う**)と、0 < m < 1 − c(符号が逆。ν は合う)。窓の幅は π²/L² と π²/2L² ほどで、L とともに狭くなる(L = 3 で 1 と 0.5、L = 5 で 0.38 と 0.19、L = 11 で 0.08 と 0.04)。
    - **L が偶数(4 以上)**:mesh が、gap の閉じうる 4 点 (0, 0)、(π, 0)、(0, π)、(π, π) を含む。C_L が変わるのは m = −2、0、2 だけで、gap のあるすべての m で C_L = C。
    - 実の側(O(2) の link と z)の ν は、C_L mod 2 である。
    - v0.62.0 の 3×3 の結果は、これで全部説明がつく:m = −1.9、−1.5 は −2 と −2c = −1 の間、m = −1 は −2c そのもの(Θ = π)、m = 0.5 は 1 − c そのもの(link が作れない)。
  - **十分条件**:どの面でも、面の全体の像 n(面) が開いた半球に入っていれば、C_L = C。
    (半球の上では接続のゲージが取れる。面の loop の位相は、測地四角形に沿った接続の積分に、2π の整数倍のずれなしに等しい。辺の像と測地線の間の差は、隣の面と打ち消し合う。)
    mesh の点の上の値だけからは、正しさは保証できない(点の間で n が球面を回ってもよい)。条件は、面の全体の像についてのものである。
    模型 (27) で調べた範囲では、この条件が破れるのは C_L ≠ C のときだけだった(ずらしていない mesh での結果。ずらした mesh では、条件が破れても C_L = C の場合がある。次の項。条件は十分条件である)。
  - **(29)〜(31)**:1 方向の模型 `sin k σ_x + (m − cos k) σ_z` の cycle の上の s の和は、L が奇数なら −c < m < 1 で 1 になる(正しくは |m| < 1)。m = −c で、k = π の両隣の d が逆向きになって link が作れない。
    L が偶数(4 以上)なら、|m| < 1 で 1。(31) の ν は 2 つの和の積なので、同じ窓で違う値になる。
  - 確かめたこと(参照実装。予想を先に書いてから計算した。7 秒):
    - 面の位相と立体角の半分の差は 10⁻¹⁵(L = 3、4、5、6、9 と m の 10 個の値の 50 個の mesh。対角線の取り方 2 通り)。
      これらの mesh では、2π の整数倍のずれはどの面でも 0 で、C_L は、測地三角形で作った写像の写像度に等しかった(予想には入れていない)。
    - C_L が変わる場所:L = 3〜12、m の 600 個の値(−3 から 3、刻み 0.01)で、変化は予想の 3 か所だけ。L が奇数のとき、二分法で求めた場所は −2c、1 − c、2 と 10⁻⁹ で一致する。`sin k_y` の符号を変えると C_L の符号が変わる。
    - 十分条件:L = 3〜8、m の 120 個の値。条件が成り立つ mesh では、すべて C_L = C。条件が破れた mesh では、すべて C_L ≠ C だった。
    - ν = C_L mod 2:L = 3〜8、m の 19 個の値(O(2) の link と z による ν と、U(1) の link による C_L)。
    - (29):L = 3〜8、m の 300 個の値で、s の和は上のとおり。(31) は 3 つの場合。
  - Wolfram Language のテスト:`NonAbelian-band-mesh`(模型 (27) の ν を m = −1.94、−1.66、−1.58、1.9 と L = 5、6、7 で。m = 1 − cos(π/5) で `$Failed`。m = −2cos(π/5) で、(π, π) を囲む面の `PlaquetteAngle` が π。(29) の s の和を 3 つの場合で)。
  - 成り立つ条件と、確かめていないこと:
    - 等級:C_L は U(1) の link から、ν は O(2) の link と z から計算していて、変わる場所は式から来る(A)。強さは 5(決めた L と m)。
    - C_L の変わる場所の式と十分条件は、ここで導いた(導出は Claude で、**利用者による確認はまだ**)。Fukui–Hatsugai–Suzuki の 2 編との照合は、次の項(v0.67.0)。
    - 「偶数の L なら正しい」は、gap の閉じる点が k = 0、π にあるこの 2 つの族の性質である。一般の模型では、gap の閉じる点を mesh が含むとは限らず、どの L でも転移のそばに違う値の窓がありうる。
    - 十分条件は 2 バンド(Bloch 球面)の場合だけである。バンドが 3 本以上の模型と、直線束に落ちない実の束(8×8 の模型)の条件は調べていない。
    - 十分条件の確認では、面の像を 9×9 点で標本した。半球の判定は反復法で、見つからなければ「入らない」とした。
    - 同論文との食い違いではない。同論文は mesh の大きさを書いていない。
- **Fukui–Hatsugai–Suzuki の格子の Chern 数との照合**(v0.67.0。新しい関数はない。`reference/fhs_reference.py` で確認。
  FHS1 = J. Phys. Soc. Jpn. 74 (2005) 1674(arXiv:cond-mat/0503172)、FHS2 = Hatsugai–Fukui–Suzuki(arXiv:cond-mat/0507466)):
  上の項の C_L は、FHS1 の (7)〜(9) の数 c̃ である。同論文(Shiozaki–Chen)は FHS1 を引用していて([10])、IV 節で、鞍点の link は測地線による内挿を表し FHS1 の方法に帰着する、と述べている。
  2 編の本文を読んで、上の 2 つの項と比べた。
  - **2 編にあること**:
    - link が作れない場合(重なりが 0)は、格子をわずかにずらせば避けられる(FHS1 の (7) の下)。上の項の (b) にあたる。
    - c̃ が変わりうるのは、どこかの面で |F̃| = π のときだけである(FHS1 の (14) の後。(14) が admissibility)。上の項の (c) にあたる。この条件の下で c̃ は一意に決まる(FHS2)。
    - mesh が十分細かければ c̃ = c で、要る細かさは (15) で見積もられる(場の強さを一様とした見積もり)。
    - gap が閉じる臨界点では、場の強さが特異になり、admissibility が破れる(FHS1、FHS2)。
  - **2 編にないこと**(この 2 編の範囲で):転移の場所の式(−2cos(π/L) など)、mesh が gap の閉じる運動量を含まないと格子の転移が連続の臨界点からずれること、面の像が半球に入るという十分条件。
    面の位相が測地多角形の立体角の半分であることは、同論文の IV 節と、そこで引かれている Berg–Lüscher(Nucl. Phys. B 190 (1981) 412)の系統のことで、新しくない(Berg–Lüscher は手元になく、読んでいない)。
  - **2 編の数値の再現**(磁束 1/3 の 3×3 の Hamiltonian の中央のバンド。固有値と固有ベクトルは自前の式):
    - c̃ = −2(N_B = 3、4、5、9、11。3 つのバンドは 1、−2、1)。|F̃| の最大は、N_B = 3 で π の 0.71 倍、N_B = 9 で 0.09 倍(FHS1 の「N_B = 9 は安全で、N_B = 3 は臨界に近い」と合う)。
    - 次近接の hopping t′ を入れた模型(FHS2)で、N_B = 15 のとき、t′ = 0.267 で c̃ = −2、0.268 で +1。
    - 測ったこと(2 編には書かれていない):中央のバンドの上の gap は、t′ = 2 − √3 = 0.2679492 で、k = (0, 2πj/3)(j = 0、1、2)の 3 点で閉じる(そこでの gap は 10⁻¹⁵。式では確かめていない)。
      この 3 点は、2 編の mesh(k_y = 2πj₂/3N_B)に、どの N_B でも入っている。そのため 2 編の mesh では、N_B = 3〜9 のどれでも、c̃ は t′ = 2 − √3 で −2 から +1 に変わる(10⁻⁶ で一致)。ずれはなく、FHS2 の「0.267 < t′_c < 0.268」と合う。
    - mesh を面の半分 (1/2, 1/2) だけずらすと、3 点は mesh から外れ、c̃ は 2 か所で変わる(N_B = 4 で 0.2148 と 0.3248、N_B = 9 で 0.2594 と 0.2785)。その間では c̃ = −1 で、−2 でも +1 でもない。
      区間の幅は 1.6/N_B² ほど。N_B = 3 では、0.20 < t′ < 0.34 のどこでも −1 である。
      (3 つの点で同時に変わると予想していたが、外れた。ずらした mesh の上では 3 点は同等でなく、変化は 1 と 2 に分かれる。)
  - **模型 (27) の 2 バンドの模型で**(予想を先に書いた。すべてそのとおり):
    - 連続の臨界点 m = −2、0 でも、L が奇数の mesh(gap の閉じる点を含まない)では link が作れて、どの面でも |F̃| < π で、C_L は 0 と −1 に決まる。格子の数が変わるのは、そこからずれた −2c と 1 − c である。
      FHS1 の「臨界点では、どの有限の N_B でも admissibility は満たせない」は、連続の場の強さ `|F₁₂| δk₁ δk₂` についての見積もりと読める。
      格子の F̃ については、gap の閉じる運動量が mesh にあるときのことである(2 編の例はその場合)。
    - −2 < m < −2c では、どの面でも |F̃| < π なのに C_L ≠ C である。(14) は c̃ を一意にする条件で、c̃ = c を保証する条件ではない(FHS1 も、そうは主張していない)。
    - 与えられた −2 < m < 0 で C_L = C になる最小の奇数の L は、2cos(π/L) > |m| となる最小の L である(m = −1.5、−1.9、−1.97 で 5、11、19)。
      転移のそばでは π/√(2 − |m|) のように大きくなる。(15) の見積もり(この模型では 1〜2)は、転移から離れた場合のものである。
    - ずらした mesh:(1/2, 1/2) だけずらすと、L が奇数なら、C_L(m) はずらさない mesh の −C_L(−m) になる(k → k + (π, π)、m → −m で d → −d)。
      L が偶数(4 以上)なら、gap の閉じうる 4 点がどれも mesh になく、C_L が変わるのは −2c、0、2c で、2c < |m| < 2 で C_L = 0(ν が違う)。
      つまり、上の項の「偶数の L なら正しい」は、「mesh が gap の閉じる点を含むなら正しい」ということである。
      一般のずれ (0.3, 0.2)、L = 6 では、3 つの転移のそばのすべてに、違う値の区間があった(予想はしていない。m = 0 のそばでは C_L = 0)。
    - 半球の十分条件は、ずらした mesh でも成り立つ(3 種類の mesh、m の 120 個の値)。ただし、条件が破れても C_L = C の場合が、360 のうち 9 あった。必要条件ではない。
  - **FHS1 の (10)〜(12) と Villain の場**:link の位相 Ã を (−π, π] に取ると `F̃ = ΔÃ + 2π n₁₂` で、c̃ = Σ n₁₂。n₁₂ はゲージに依り、和は依らない(27 個の mesh、2 つのゲージ。|n₁₂| ≤ 2)。
    この節の `VillainFromLinks` は、同じことを [−π, π) で行う。flux n は −n₁₂ である(位相がちょうど π の link があると、その coboundary だけ違う。実の状態ではそういう link がある。和は変わらない)。
    よって c̃ は `-THooftFlux[VillainFlux[VillainFromLinks[θ, dims]], dims][[1, 2]]` で、(14) は `VillainAdmissibleQ[…, dims, Pi]` である。
    FHS の方法は、バンドの Berry 接続の link を Villain の場に直すことにあたる。
  - **FHS1 の (16) と s**:(16) は、複数のバンドでは、link を重なりの行列式の位相にする。実の frame では、これは `det w = (−1)^s` で、同論文の s(w₁ の cochain)である。
    δs = 0 なら、場の強さはどの面でも 0 で、数は 0 になる。cycle に沿った link の積は `(−1)^(s の和)`((27) と (31) の 3 つの場で確認)。
    実のバンドでは FHS の数は s しか見ないので、同論文は持ち上げ u と z を足して w₂ を取り出している、と整理できる。
  - Wolfram Language のテスト:`Villain-band-chern-number`(`VillainFromLinks` と `THooftFlux` で、2 バンドの模型の C_L を L = 5、6 と 4 つの m で。FHS の Hamiltonian の −2(3×9 の mesh)と、15×45 の mesh での −2、+1)、
    `NonAbelian-band-shifted-mesh`(模型 (27) の ν を、L = 5 の m = −2 で、また (1/2, 1/2) だけずらした L = 6、5 の mesh で)。
  - 成り立つ条件と、確かめていないこと:
    - 等級:2 編の数値(c̃ = −2、N_B = 15 での −2 と +1)の再現は B(固有値と固有ベクトル、link、位相は別の実装)。ずらした mesh での予想と、臨界点での |F̃| < π は A。強さは 5。
    - 「2 編にない」は、この 2 編についてだけである。FHS の方法を使う文献は多く、粗い mesh やずらした mesh での転移のずれを扱ったものがあるかどうかは調べていない。
    - t′ = 2 − √3 は数値で見つけた値で、式で確かめていない。Hatsugai–Kohmoto(Phys. Rev. B 42 (1990) 8282。FHS2 の [16])は読んでいない。
    - 2 編の図は見ていない(本文だけを読んだ)。FHS1 の Fig. 2、Fig. 3(n₁₂ の配位と、ゲージの継ぎ合わせ)は再現していない。
    - FHS1 の文(admissibility と臨界点)の読み方は、著者に確かめていない。食い違いとしては扱わない。
- まだないもの:W₃ の類が自明でない例(torsion のある 3 次元の複体。周期的な格子では、上のとおりいつも自明)、
  一般の場での「十分に細かい」の必要条件と、乱数の配位での monopole の割合、3 次元以上の複体の上の束の w₂ の例、3 次元のバンド模型、
  z を力学変数にした重み(Chen の構成の意味での Villain 化。分配関数には群の上の積分が要る)。

**非可換ゲージ群の Villain 化へ:SU(2) の場の、面と立方体の中への内挿**(v0.81.0。`SU2PlaquetteInterpolation`、`SU2DirectionInterpolation`、`SU2CubeHolonomy`、`SU2CubeInterpolation`、`SU2CubeLine`、`SU2HypercubeLine`。`reference/su2interpolation_reference.py` で確認)

7 節の「大きな目標」の段階 3 の最初で、Zhang–Chen(arXiv:2411.07195。読んだのは第 4 版)の 3.1 節の内挿の関数と、(45)〜(48) の線を、SU(2) の行列の計算として置いたものである。
同論文の構成では、link の変数のほかに、面ごとの符号 ξ_p = ± と単位ベクトル k̂_p、立方体ごとの位相、超立方体ごとの整数がある。立方体の重みは、位相の鞍点を中心にする。
(49) は、その鞍点を超立方体の境界の立方体について足したもの(mod 2π)を、立方体の中へ内挿した場の Wilson line の積分で与える。
ここにあるのは、その被積分関数を作る関数である。積分は、次の小節(v0.82.0)にある。以下の式番号は同論文のもの。

- **規約**(同論文の Fig. 4、5、8、9 から読んだ):link {x, μ} の変数 U(x, μ) は、x + μ̂ から x への Wilson line で、ゲージ変換で `w(x) U w(x + μ̂)⁻¹` になる(この層のほかの関数と同じ)。
  面 {m, {a, b}}(a < b)の holonomy は `u_p = U(m, b) U(m + b̂, a) U(m + â, b)⁻¹ U(m, a)⁻¹`(m → +â → +b̂ → −â → −b̂ の loop。同論文の (02310))。
  この層のほかの関数が使う `u1 u2 u3⁻¹ u4⁻¹` の逆である(trace は同じ)。
  面の変数は、ξ_p = − の面だけを key にした association(値が k̂_p)で渡す。key にない面は ξ_p = + である。`k̂_p·σ` は、面の基点 m の w(m) で共役に変わる((25))。
- **面の中への内挿**:`SU2PlaquetteInterpolation[u, y]` は g₊(u, y) = u^y((23)。1 から u への測地線)、`SU2PlaquetteInterpolation[u, y, k]` は g₋((24)。k̂ の向きに 1 から −1 へ、次に −1 から u へ)、
  `SU2PlaquetteInterpolation[u, y, x]`(x は 0 から 1 の数)は、その間をつなぐ g̃_x((41))。`SU2DirectionInterpolation[y, t1, t2]` は、2 つの単位ベクトルの間の r̂((36)、(37))。
- **立方体の中への内挿**:立方体 {x, {a, b, c}}(a < b < c)で、`SU2CubeHolonomy` は高さ y(c 方向)の断面を一周する u_c(y)((28)。4 つの側面の内挿と link の積)、
  `SU2CubeInterpolation` は、それを断面の中へ内挿する h((34)、(35)、(39)、(43))。底の面 {x, {a, b}} と上の面 {x + ĉ, {a, b}} の ξ の組で、4 つの h のどれかが決まる。上の面の k̂ は、link で x へ運ぶ。
- **線**:`SU2CubeLine` は、立方体の中の x + ν̂ から x への線 R((45)、(46))。`SU2HypercubeLine` は、超立方体 {x, {d1, d2, d3, d4}} の立方体 {x + d̂1, {d2, d3, d4}} の境界の上の点についての、
  x + d̂1 から x への線 T((47)、(48))。点は、面 {μ, s}(μ 方向の座標が x のものなら s = 0、x + μ̂ のものなら s = 1)と、その面の上の 2 つの座標で指定する。
  T は、立方体の境界(球面)から SU(2) への写像で、(49) の第 1 項は、この球面が囲む体積である。
- **確かめたこと**(予想を先に書いた。乱数の u、k̂ と、2⁴ の格子の決めた場。その場は、link の角度が 2.4 までで 1 から遠く、面の 3 分の 1 が ξ = −):
  - g₊、g₋、g̃_x の端の値 (21)、ゲージ変換での共役 (26)、g̃₀ = g₋(k̂ = t̂)と g̃₁ = g₊ (42)。200 組の乱数で 10⁻¹⁵ 程度。
  - r̂ の端の値と回転 (38)。r̂(y) は、t̂₁ と t̂₂ を結ぶ大円の弧の上にあり、y = 1/2 で弧の中点である(手で導いた。(36) の道は、trace の等しい 2 点を結ぶ S³ の測地線である)。
    ただし、t̂₁ からの角度は y に比例しない。2 rad 離れた 2 方向では、y = 1/4 での角度は全体の 0.2137、3 rad では 0.0426 である。
    予想では「4 分の 1 から数 % のずれ」としていて、ずれの大きさは外れた。t̂₂ が −t̂₁ に近いと、r̂ は y = 1/2 の近くで急に回る。同論文も、角度が y に比例するとは書いていない。
  - 4 通りの h(底と上の ξ の組)で、端の値 (29)、底 (30)、上 (31)、共役 (33) と、y_c = 1/2 での連続性。3 つの立方体で 10⁻¹⁵ 程度(側面には ξ = ± の両方がある)。
  - R の端の値とゲージ変換 (52)。T の値が、立方体の 12 本の辺のすべてで、隣り合う 2 つの面の式で一致する(2 つの超立方体、辺ごとに 5 点。10⁻¹⁵ 程度)。
    角 x + d̂1 では link、反対の角では 7 本の link の積になる。ゲージ変換で `T → w(x) T w(x + d̂1)⁻¹`。
    辺の上の一致は、同論文が「確かめられる」と書いている (48) の中身である。(29)〜(31) と、面の変数の基点の取り方が、3 つの向きの立方体で整合していることを見ている。
  - link がすべて 1 の場では T = 1。その 1 つの面を ξ = − にすると、u_c(y) は y ≤ 1/2 で `e^{2πi y k̂·σ}` で、y > 1/2 では結果がない(u_p = 1 では g₋ が定まらない)。
- **性質のほかに見たこと**(参照実装の g):h は連続だが、y_b = 1/2 と y_c = 1/2 に折れ目がある(微分が跳ぶ)。y_b について滑らかなのは g₊ を使う場合(ξ₁ = ξ₂ = +)だけである。
  側面に ξ = − の面があると、ξ₁ = ξ₂ = + でも u_c に y_c = 1/2 の折れ目が出る。
  乱数の link(面はすべて ξ = +)では、Haar 測度の 960 個の立方体のうち、`min_y tr u_c(y)/2` が −0.9 より小さいものが 9.9%、−0.99 より小さいものが 0.8% あった(0 より小さいものは 86%)。
  link の角度が 1.0 までなら、−0.9 より小さいものはなく(0 より小さいものが 22%)、0.5 までなら、0 より小さいものもなかった。
  同論文の (54) は、この最小値が −1 になるところで |ν_c| を 0 にすることを求めている。上の数は、粗い配位がそこにどのくらい近づくかの目安である(乱数の標本 1 つで、誤差は見積もっていない)。
- Wolfram Language のテスト:`NonAbelian-su2-plaquette-interpolation`(1 組の u、k̂ での 3 つの道と r̂ の値、(21)、(26)、(42)、(38)、弧の中点、結果のない場所)、
  `NonAbelian-su2-cube-interpolation`(2⁴ の決めた場。u_c(0.3)、4 通りの ξ の組での h の値、2 つの立方体での (29)〜(31)、(33) と y_c = 1/2 での連続性)、
  `NonAbelian-su2-interpolated-lines`(同じ場。R と T の値、R の端の値と (52)、2 つの超立方体での 12 本の辺の上の T の一致、2 つの角、T のゲージ変換、link がすべて 1 の場、結果のない引数)。
- 成り立つ条件と、確かめていないこと:
  - 等級:確かめたのは、同論文が内挿の関数に求めている性質((21)、(26)、(29)〜(31)、(33)、(38)、(42)、(52))と、辺の上の一致で、どれも A(性質から)。強さは 5。
    同論文には数値がないので、関数の値そのものを比べる相手はない。参照実装(四元数)と Wolfram Language(行列)は別の実装だが、式と図の読み方は共通である。
  - 図の頂点の番号と loop の向きの読み方(上の「規約」)は、著者に確かめていない。読み違えがあれば、(29)〜(31) か辺の上の一致が破れると考えられ、破れていない。
    ただし、すべての loop の向きを一斉に逆に読むような読み違えは、これらの性質では見つからないと思われる(試していない)。
    v0.81.0 では、ここに「それは (49) の符号で初めて効く」と書いていたが、正確ではなかった。積をすべて逆の順に読むと、(49) は全体の符号が変わるのではなく、−A の場の値になる。
    A と −A の値は、交換子の項の符号が違う。次の小節の、連続極限との比較で区別した。
  - 連続性は、y_c = 1/2 をはさむ 2 点(2×10⁻⁹ 離れた点)の差と、辺の上の一致で見ただけである。面の内部での連続性は式の形から出るが、数値では確かめていない。
  - 内挿が定まらない場所(u_p = −1 での g₊、u_p = 1 での g₋、u_c(y) = ±1、向きが逆の 2 つのベクトル)では `$Failed` を返す。その近くでの数値の振る舞いは見ていない。
  - この小節にないもの:(49) の積分(次の小節)、|ν_c| の式((54)〜(57))、重み(どちらも、v1.0.3 で参照実装による探索。関数はない)、Lüscher の構成との比較(v1.0.2)、SU(N)(N ≥ 3)。

**非可換ゲージ群の Villain 化へ:SU(2) の Chern–Simons 位相の鞍点の数値積分**(v0.82.0。`SU2SaddleTerms`、`SU2SaddlePhase`。`reference/su2saddle_reference.py` で確認)

前の小節の線 T と R から、Zhang–Chen(arXiv:2411.07195。読んだのは第 4 版)の (49) の右辺を、数値積分で計算する。
(49) は、超立方体 h の境界の立方体の位相の鞍点の和 (dα⁽⁰⁾)_h を mod 2π で与える式で、右辺は 2 つの項の和である。ここでは W、P と呼ぶ(同論文の記号ではない)。

- **式**(超立方体 {n, {1, 2, 3, 4}} について。c は立方体 {n + 1̂, {2, 3, 4}}):
  `W = −(ε^{1μνρ}/12π) ∫_c d³x tr[(T⁻¹∂_μT)(T⁻¹∂_νT)(T⁻¹∂_ρT)]`、
  `P = −(ε^{1μνρ}/4π) ∫_p d²x tr{T⁻¹[A ∂_νB ∂_ρC⁻¹ + ∂_νA B ∂_ρC⁻¹ + ∂_νA ∂_ρB C⁻¹]}`。
  p は、c の面のうち μ 方向の座標が n + μ̂ のもので、その上で A = R_{n,1;μ}(x − 1̂)、B = R_{n+μ̂,μ;1}(x)、C = R_{n+1̂,1;μ}(x)、T = A B C⁻¹ である。
- **計算のしかた**:
  - W:SU(2) を単位 S³ と見る。L_μ = T⁻¹∂_μT = i ℓ_μ·σ と書くと ε^{1μνρ} tr[L_μ L_ν L_ρ] = 12 ℓ₂·(ℓ₃×ℓ₄) なので、W は、立方体の境界(球面)の T による像が S³ の上で囲む、向きつきの体積の −1/π 倍である。
    S³ の全体の体積 2π² が 2π にあたるので、W は mod 2π でだけ決まる。
    基点 g₀ を決めて `T g₀⁻¹ = cos θ + i sin θ m̂·σ` と書くと、体積の形は d[F(θ) dΩ(m̂)]、F(θ) = (θ − sin θ cos θ)/2 である。体積は、6 つの面(外向き)の上の F(θ) dΩ(m̂) の積分の和になる。
    同論文の (50)、(51) は、同じ量を T の対角化で境界の上の積分に直す式である。**(51) そのものは実装していない。** 上の形は、ここで手で導いた。
    各面を size × size の升に切り、升を 2 つの三角形に分けて、三角形ごとに「3 つの頂点での F の平均 × 3 つの m̂ が張る立体角」を足す。
    g₀ は、格子点での T の値をすべて足して規格化したものにした。T と同じようにゲージ変換で変わるので、W は変わらない。
  - P:μ = 4 の面では A と C が link そのもので、寄与がない。残りの 2 つの面で、升ごとに、4 つの頂点での A、B、C⁻¹ の値の平均と、2 つの方向の差から、被積分関数を作る。
  - size は偶数に限る(内挿の折れ目 y = 1/2 が、升の境界に来るように)。この小節の格子は等間隔である(場に合わせた格子は、次の小節。v0.83.0)。
- `SU2SaddleTerms[links, directions, dims, {x, {d1, d2, d3, d4}}, size]` は {W, P} を返し、`SU2SaddlePhase` は W + P を (−π, π] に入れた値を返す。
  内挿が定まらない点が格子の上にあるときと、size が偶数でないときは `$Failed`。
- **計算の前に手で導いたこと**:link が `e^{i a σ₃}` で、面の角度 f_ab(u_p = `e^{−i f_ab σ₃}`)が場所に依らないとき、W = 0 で、size → ∞ で P → (f₁₂f₃₄ − f₁₃f₂₄ + f₁₄f₂₃)/π。
  これは 2π × (1/4π²) f∧f で、符号は方向の順 1、2、3、4 だけで決まる(積の順の読み方には依らない)。
- **確かめたこと**(予想を先に書いた。場は、前の小節のテストと同じ式で作った 2⁴ の場で、link の角度の上限を変えたもの):
  - 可換な場:W = 0。P と上の式の差は、size = 2、4、8、16、32 で 3.8×10⁻⁵、9.4×10⁻⁶、2.3×10⁻⁶、5.9×10⁻⁷、1.5×10⁻⁷(1/size² で減る)。
  - ゲージ不変性:W と P のそれぞれが、size を固定したままで、ゲージ変換で変わらない(2 つの場、2 つの超立方体で、差は 3×10⁻¹⁵)。
    離散化がゲージ変換と両立しているためで、(52) から従う性質を、離散化の誤差なしに見ている。積分の正しさは、これでは分からない。
  - 基点への非依存:g₀ を角 n + 1̂ での T の値にしたときとの W の差は、size = 8、16、32 で −1.2×10⁻²、−2.9×10⁻³、−7.3×10⁻⁴(1/size²)。
    同論文は (51) の後で、対角化の取り方は 2πℤ しか変えないと述べている。それに対応する確認だが、同じものではない(対角化の式は実装していない)。
  - 閉じた格子での和 (53):2⁴ の周期的な格子の 16 個の超立方体の W + P の和(mod 2π)。面がすべて ξ = + の場で、
    link の角度が 1.0 までなら、size = 8、16、32、64 で −8.5×10⁻²、−2.1×10⁻²、−5.1×10⁻³、−1.3×10⁻³。1.6 までなら −3.4×10⁻¹、−7.3×10⁻²、−1.6×10⁻²、−3.9×10⁻³。
    どちらも 1/size² で 0 に近づく。後者では、W の和が −0.98、P の和が +0.97 で、1 の程度の量が打ち消している。
  - 連続極限:滑らかな非可換の場 A_μ(x) = (c_μ + M_μν x_ν)·σ(c と M は [−1, 1] の一様乱数)の中の、辺 a の超立方体 1 つ。link は、x + μ̂ から x への線の P exp(i∫A)。
    W + P(size = 16)と (1/4π)∫_h tr(F∧F)(F = dA − iA∧A。同論文の (1))の比は、a = 0.1、0.05、0.025 で 1.114、1.051、1.024。−A の場では 1.722、1.291、1.133。
    どちらも 1 に近づき、1 との差は a に比例する(予想では a² としていて、外れた。理由は調べていない)。
    A の link での値を −A の積分で割ると −3.13、−2.46、−2.23 で、1 には近づかない。A と −A の積分は、交換子の項 2i tr(dA∧A∧A) の符号が違う。
  - 積を逆の順に読んだ場合:すべての link を転置して W の符号を変えると、同論文の式の積をすべて逆の順に読んだ計算と同じ値になる(転置は積の順を逆にし、trace を変えない。W の被積分関数は符号を変える)。
    この値は、−A の積分に近づいた(比 1.743、1.294、1.134)。だから、上の連続極限との比較は、2 つの読み方を区別する。前の小節の確認は、区別しない。
- **等間隔の格子では確かめられなかったこと**(予想は「ξ = − の面のある場でも、和は 0 に近づく。速さは落ちるかもしれない」。そのとおりとは言えなかった。
  v0.83.0 で、場に合わせた格子と外挿を使って、0 に近づくことを確かめた。次の小節):
  - link {(0, 0, 0, 0), 4} を −1 倍し、そのまわりの 6 つの面を ξ = −(k̂ = (0, 0, 1))にした場。和は、角度 1.0 までで −0.165、−0.055、−0.006(size = 16、32、64)、
    1.6 までで −0.502、−0.085、−0.013。1.3 までの場では −0.277、+0.153、+0.192、+0.034(size = 16、32、64、128)で、単調に減ってはいない。
  - 前の小節のテストの場(角度 2.4 まで。面の 3 分の 1 を、場所で決めた規則で ξ = − にしたもの):+0.117、+0.162、+0.043(size = 16、32、64)。
  - 面がすべて ξ = + でも、角度が 2.4 までの場では +0.640、+0.547、+0.282、+0.055(size = 16、32、64、128)。
  - これらでは、和は小さくなっていくが、極限が 0 であることも、収束の速さも、読み取れない。
    探索では、遅いのは少数の超立方体だった。粗い場には、u_c(y) が −1 に近づく立方体がある(そこでは内挿が急に変わる)。それが原因と考えているが、超立方体ごとに対応を確かめてはいない。
    (v0.83.0:ξ = − の面のある場では、主な原因は別だった。ξ = − の面の内挿は、面の全体で速く回る。次の小節)
    link が 1 に近い立方体では、側面の 1 つだけを ξ = − にすると、u_c(1/2) が −1 に近くなる。ξ = − の面を holonomy と関係なく置いた場は、内挿が定まらない所に近い。
- Wolfram Language のテスト:`NonAbelian-su2-saddle-abelian`(可換な場。W = 0、size = 8 での P の値、上の式との差が size = 16 で 3.9 分の 1 より小さくなること、link がすべて 1 の場で 0、
  内挿が定まらない場と、偶数でない size、size = 0、3 次元の升で `$Failed`)、
  `NonAbelian-su2-saddle-terms`(角度 1.0 までの場の 2 つの超立方体での W、P の値(size = 8)、角度 2.4 までで ξ = − の面のある場での値(size = 4)、両方の場でのゲージ不変性、16 個の超立方体の和の値(size = 4))。
  テストは size = 4、8 での値とゲージ不変性を固定するだけである。size = 4 での和は −0.36 で、0 に近いことは見ていない。収束は、参照実装で見た。
- 成り立つ条件と、確かめていないこと:
  - 等級:可換な場の式、ゲージ不変性、基点への非依存、(53)、連続極限との比較は、どれも (49) の式とは別の原理から出る確認(A)で、強さは 5。
    この小節で (53) を確かめたのは、面がすべて ξ = + で、link の角度が 1.6 までの 2 つの場だけである(ξ = − の面のある場と粗い場は、次の小節)。連続極限は、1 つの場の 1 つの超立方体だけである。
  - 同論文に (49) の数値はないので、値そのものを比べる相手はない。参照実装(四元数)と Wolfram Language(行列)は別の実装だが、式と図の読み方は共通である。
  - 「積を逆の順に読むことは、link の転置と W の符号の反転にあたる」は、ここでの議論である。ほかの種類の読み違え(たとえば 1 つの図だけの読み違え)は、前の小節の辺の上の一致で見つかると考えているが、網羅してはいない。
    図の読み方は、著者に確かめていない。
  - Wolfram Language のコードは、参照実装を 1 行ずつ行列の計算に移したもの(Python)と値が一致することを見ただけで、この文書を書いた時点では実行していない。
  - この小節の積分は等間隔の格子で、誤差の見積もりは返さない。粗い場と ξ = − の面のある場では、上のとおり遅い(v0.83.0 の `SU2SaddleExtrapolation` は、場に合わせた格子、その細分、外挿の 3 つの値を返す)。
  - まだないもの:|ν_c| の式((54)〜(57))、重み、超立方体ごとの整数(v1.0.3 で、参照実装による探索。関数はない。この節の「|ν_c| が 0 になる速さ」と「重みと、鞍点の外の変数」の小節)、(49) で別の立方体を選んだ場合(向きを変えた式は v0.88.0)、Lüscher の構成との比較(v1.0.2)、電荷の分かっている配位、SU(N)(N ≥ 3)。

**非可換ゲージ群の Villain 化へ:場に合わせた格子と外挿。ξ = − の面のある場での、閉じた格子での和**(v0.83.0。`SU2SaddleGrid`、`SU2SaddleExtrapolation`、`SU2SaddleTerms` と `SU2SaddlePhase` の格子を渡す形。`reference/su2grid_reference.py` で確認)

前の小節では、閉じた格子での和 (53) を、ξ = − の面のある場と粗い場で確かめられなかった。ここでは、積分の格子を変えて確かめた。式と、升ごとの離散化は、前の小節のままである。

- **格子を渡す形**:W と P の和は、升の頂点での値だけを使い、被積分関数は、どちらも面の上の 2-form である。だから、面の格子は、2 つの座標のリストの積なら何でもよい。
  `SU2SaddleTerms` と `SU2SaddlePhase` の最後の引数に、方向 d2、d3、d4 の座標のリスト {g2, g3, g4} を渡せるようにした。1 つの方向のリストは、その方向を含むすべての面で共通に使う(6 つの面の三角形が、閉じた面になるように)。
  リストは、0 から 1 まで増加し、1/2 を含むこと(内挿の折れ目が 1/2 にある)。等間隔の 3 つのリストは、整数の引数と同じ値を返す。
- **場に合わせた格子**(`SU2SaddleGrid[links, directions, dims, {x, {d1, d2, d3, d4}}, size]`):等間隔の size 区間から始めて、次の操作を 2 回行う(6 番めの引数で回数を変えられる。0 回は等間隔)。
  方向ごとに、区間の monitor を、その区間の両端での行列の差(Frobenius ノルム)の最大とする。最大は、その方向を含む面、その上の T(下の面と上の面)と A、B、C、もう 1 つの座標について取る。
  区間の重みは、monitor +(区間の長さ)×(monitor の和)。新しい点は、重みの累積を等分する所に置く。[0, 1/2] と [1/2, 1] のそれぞれに size/2 区間を置き、1/2 は格子の点のまま残す。
  monitor はゲージ変換で変わらないので、格子も、その上の W と P も変わらない。
- **外挿**(`SU2SaddleExtrapolation[links, directions, dims, {x, {d1, d2, d3, d4}}, size]`):{{W₁, P₁}, {W₂, P₂}, {W, P}} を返す。
  順に、場に合わせた格子(size 区間)の上の値、その格子のすべての区間の中点を足した格子(2 size 区間)の上の値、外挿 W = W₂ + (W₂ − W₁)/3(差は (−π, π] に入れる)と P = P₂ + (P₂ − P₁)/3。
  2 つの和は 2 次の精度で、区間をすべて半分にすると、主要な誤差は、どんな格子でも 4 分の 1 になる(升ごとの誤差が、升の辺の長さの 2 次式 × 面積の形だから。数値でも、比は 4 に近づく)。外挿は、その次数を消す。
  最後の引数にリスト {g2, g3, g4} を渡すと、そのリストから始める。
- **確かめたこと**(予想を先に書いた。ただし外挿は、最初の結果を見てから加えた。下の「予想と違ったこと」):
  - 等間隔のリストでは、前の小節の参照実装と同じ値になる(差は 0)。
  - 可換な場(面の角度が一定)では、場に合わせた格子は等間隔のままである(点の移動は 2×10⁻¹⁶)。8 区間と 16 区間からの外挿は、前の小節の式と 9×10⁻¹¹ で合う(16 区間の値は 5.9×10⁻⁷ ずれている)。
  - ゲージ変換で、格子の点は 2×10⁻¹⁶、W と P は 3×10⁻¹⁵ しか変わらない(2 つの場、2 つの超立方体、8 区間)。
  - 1 つの超立方体で、格子を細分していくと、差は 4 分の 1 に近い比で減る(1 本の link を −1 倍した場。8 区間の格子と、その細分 16、32、64 区間で、W + P は 0.3665、0.4472、0.4617、0.4650。差の比は 5.6、4.3)。
  - **(53)**:2⁴ の周期的な格子の 16 個の超立方体の W + P の和(mod 2π)。3 つの数は、順に、場に合わせた格子、その細分、外挿。
    - 1 本の link {(0, 0, 0, 0), 4} を −1 倍し、まわりの 6 面を ξ = − にした場。角度 1.0 まで:16 区間から −0.2214、−0.0669、−0.0155。32 区間から −0.0591、−0.0155、−0.0009。
      1.3 まで:16 区間から +0.0062、+0.1671、+0.2207。32 区間から −0.0218、−0.0133、−0.0104。64 区間から −0.0122、−0.0034、−0.0005。
      1.6 まで:16 区間から −0.2174、−0.0278、+0.0354。32 区間から −0.0450、−0.0110、+0.0004。
    - 内挿のテストの場(角度 2.4 まで。面の 3 分の 1 が ξ = −。立方体の底と上の ξ の 4 通りの組が、すべて現れる):32 区間から +0.1156、+0.0236、−0.0071。64 区間から +0.0219、+0.0046、−0.0011。
    - 面がすべて ξ = + の粗い場。角度 2.4 まで:16 区間から +0.0889、+0.0362、+0.0186。32 区間から +0.0142、+0.0047、+0.0015。2.0 まで:32 区間から +0.0126、+0.0028、−0.0005。
    - 前の小節で確かめられた滑らかな場(面はすべて ξ = +)。角度 1.0 まで:8 区間から −0.0814、−0.0207、−0.0004。32 区間から −0.00506、−0.00126、+0.00001。1.6 まで:8 区間から −0.2890、−0.0664、+0.0078。32 区間から −0.0147、−0.0036、+0.0001。
    - まとめると、前の小節で読み取れなかった 6 つの場のすべてで、32 区間(細分して 64)からの外挿は 0.011 以内で、遅い 2 つは、64 区間(細分して 128)から 0.0012 以内である。
      等間隔の格子では、128 区間でも、角度 1.3 までの場が +0.034、角度 2.4 までの場が +0.055 だった。
    - (53) は、(49) の式そのものではない性質である(鞍点の和が、ある量の d であること)。だから、これは、第 2 の方法の式((24) と、(34)〜(44) のうち ξ = − の面を含むもの)の読み方の、別の原理からの確認(A)になる。
- **予想と違ったこと**:
  - 予想では、場に合わせた格子だけで、誤差が 32 区間から 1/size² で減るとしていた。ξ = − の面のある場では、格子を場に合わせても良くならなかった(角度 1.0 までの場の 32 区間で、等間隔 −0.055、場に合わせた格子 −0.059)。
    理由は、計算の後で分かった。ξ = − の面の内挿は、座標が 0 から 1/2 に進む間に、1 から −1 まで半周する((24))。線は、その面の全体で速く回っていて、狭い場所で急に変わるのではない。点を集める場所がない。そこで効くのは外挿である。
    前の小節に「u_c が −1 に近づく立方体が原因と考えている」と書いたのは、ξ = − の面のある場については、当たっていなかった。
  - 面がすべて ξ = + の粗い場では、線は狭い場所で急に回る。そこでは格子が効く(角度 2.4 まで、32 区間で、等間隔 +0.547、場に合わせた格子 +0.014)。
  - 外挿は、この結果を見てから加えた。計算の前に書いた計画にはなかった。予想した極限(0 mod 2π)は合ったが、そこへ行く方法は、予想と違った。
  - 「操作は 2 回で足りる(3 回めで変わる量は、size 区間と 2 size 区間の差より小さい)」は、6 つの場のうち 5 つで合い、1 つ(角度 1.3 までの場。0.0103 と 0.0096)で合わなかった(32 区間。探索での値で、参照実装は出さない)。
- Wolfram Language のテスト:`NonAbelian-su2-saddle-grid`(可換な場で格子が等間隔のまま、等間隔のリストと整数の引数の一致、不均一なリストの上の値、1 本の link を −1 倍した場の 8 区間の格子とその上の値、ゲージ不変性、0 回と 2 回、結果のない引数)、
  `NonAbelian-su2-saddle-extrapolation`(可換な場の 4 区間からの外挿が前の小節の式と 10⁻⁸ で合うこと、2 つの場の 1 つの超立方体での 3 つの組の値、リストを渡す形、ゲージ不変性、滑らかな場の 16 個の超立方体の和、link がすべて 1 の場、結果のない引数)。
  テストは 4 区間と 8 区間での値を固定するだけである。滑らかな場の 16 個の超立方体の和は、−0.3608(4 区間)、−0.0820(8 区間)、+0.0109(外挿)。収束は、参照実装(引数 `long`)で見た。
- 成り立つ条件と、確かめていないこと:
  - 外挿が意味を持つのは、2 つの格子の値がすでに近いときだけである。16 区間からの外挿は、角度 1.3 までの場で 0.22 外れる(細分しても誤差が 4 分の 1 にならない範囲)。
    ξ = − の面のある場では、4 区間は少なすぎる(テストの場で、W が細分で 0.43 変わる)。
  - 誤差の見積もりは返さない。3 つの組(格子、細分、外挿)の差が、目安になるだけである。
  - 操作の回数(2 回)と重みの形は、調整していない。重みの第 2 項を 0.3 倍にすると、32 区間からの外挿は、遅い 2 つの場で −0.0050、−0.0027 になった(−0.0104、−0.0071 の代わり。探索での値で、参照実装にこの形はない)。場が 2 つだけなので、採用していない。
  - 試したのは、2⁴ の格子の 6 つの場と、滑らかな 2 つの場である。ξ = − の面の置き方は、1 本の link のまわりの 6 面と、場所の規則で決めた 3 分の 1 の、2 通りだけ。大きい格子、Monte Carlo の配位は試していない。
  - 極限が 0 であることは、数値で見ただけである(残りは 0.0005 から 0.011)。外挿の後の誤差の形は調べていない。
  - 図の読み方は、著者に確かめていない(前の 2 つの小節と同じ)。(53) の確認は、読み方が全体として整合していることを示すが、(49) の値そのものを比べる相手は、いまもない。
  - Wolfram Language のコードは、参照実装を 1 行ずつ行列の計算に移したもの(Python)と値が一致することを見ただけで、この文書を書いた時点では実行していない。
  - まだないもの:|ν_c| の式((54)〜(57))、重み、超立方体ごとの整数(v1.0.3 で、参照実装による探索。関数はない。この節の「|ν_c| が 0 になる速さ」と「重みと、鞍点の外の変数」の小節)、(49) で別の立方体を選んだ場合(向きを変えた式は v0.88.0)、Lüscher の構成との比較(v1.0.2)、電荷の分かっている配位、SU(N)(N ≥ 3)。

**非可換ゲージ群の Villain 化へ:鞍点での電荷と、電荷の分かっている配位**(v0.84.0。`SU2SaddleCharge`。`reference/su2charge_reference.py` で確認)

- **定義**:Zhang–Chen の経路積分では、超立方体 h に q_h = (dα)_h/2π + s_h(s_h は整数)があり、電荷は Q = Σ_h q_h = Σ_h s_h である((7)、(8))。
  鞍点では、α は各立方体の α⁽⁰⁾ で、s_h は |q_h| を最小にする整数(重み W₄ は |q_h| について減少する。(9))なので、q_h は「(dα⁽⁰⁾)_h mod 2π を (−π, π] に入れたもの」の 1/2π 倍、つまり (49) の位相の 1/2π 倍である。
  `SU2SaddleCharge[links, directions, dims, size]` は、周期的な 4 次元の格子のすべての超立方体について `SU2SaddlePhase` を足して、2π で割る。丸めない実数を返す。積分が正確なら、(53) により整数である。
  5 番めの引数を `True` にすると、超立方体ごとに `SU2SaddleExtrapolation` の外挿を使う。
  同論文は(11 ページ)、Lüscher の幾何的な構成は、plaquette が 1 に近い場でのこの鞍点だと述べている。Lüscher の構成は実装していないので、比べていない(v1.0.2 で、Python の参照実装で比べた。この節の「Lüscher の構成との比較」の小節)。
- **電荷の分かっている配位**(予想を先に書いた。面はすべて ξ = +):
  - 可換な一定の磁束。トーラス L⁴ の上で、link は `e^{i a σ₃}`、a₂ = f x₁、x₁ = L − 1 の上だけ a₁ = −f L x₂、f = 2πn/L²。方向 3、4 にも同じ形で n′。連続の電荷は (1/4π²)∫f∧f = 2nn′。
    v0.82.0 の式から、超立方体ごとの値は f f′/π に近づくので、Q_s → 2nn′ と予想した。
    2⁴、n = n′ = 1(面の角度は π/2):等間隔の 4、8、16 区間で 2.0526、2.0129、2.0032。4 区間、8 区間からの外挿は 1.999712、1.999982。n′ = −1 では符号が逆。4⁴ では、(1, 1) で 2.0032、(2, 1) で 4.0161(4 区間)。
    「4 区間からの外挿の誤差は 10⁻⁵ 以下」という予想は外れた(2.9×10⁻⁴)。
  - instanton(Belavin–Polyakov–Schwarz–Tyupkin の解。特異ゲージで `A_μ = η̄_{aμν} y_ν σ_a ρ²/(y²(y² + ρ²))`、y = x − c。c は超立方体の中心。周期的な格子 L⁴ に切り取り、周期的な像は足していない)。
    符号は、格子の和を計算する前に、A の差分から決めた:F = dA − iA∧A で、密度 (1/8π²)tr(F∧F) は、η̄ で +(6/π²)ρ⁴/(y² + ρ²)⁴、η で逆符号(2 点で、比が ±1 に 2×10⁻⁸)。
    link は閉じた形で書ける(A_μ の色の向き η̄_{aμν} y_ν は、方向 μ の link の上で変わらない。link は `exp(−iΘ n̂·σ)` で、Θ は arctan の差)。順序つきの指数関数(400 分割)と 2×10⁻⁷ で合う。
    結果:4⁴、ρ = 1.2、8 区間で Q_s = +1.0034(η̄)、−1.0034(η)。8 区間からの外挿で +1.000004。6⁴、ρ = 1.5 で +1.0024。
  - 小さい instanton は格子を抜ける。4⁴ で、ρ = 0.3、0.7、0.75、0.80、0.85、0.90 は Q_s ≈ 0(0.00002 から 0.0097)、ρ = 0.95、1.00、1.2 は ≈ 1(0.9975、0.9996、1.0034)。
    中心のまわりの超立方体の W + P は、ρ = 0.90 で −3.05、0.95 で +2.80。ρ が小さいと、この超立方体で |q_h| > 1/2 になり(s_h を選ぶ前)、s_h が電荷を持ち去る。
    飛ぶ場所の予想(0.5 から 0.8)は外れた。0.90 と 0.95 の間だった(中心が超立方体の中心にある場合。v0.85.0 で 0.908。ほかの位置は次の小節)。
  - ゲージ変換で、超立方体ごとの W、P は 7×10⁻¹⁶ しか変わらない。instanton(ρ = 1.2)のすべての link に、角度 0.1 までの元を掛けても、Q_s = +1.0042。
  - 電荷のない場(テストの場。角度 1.0 まで、2⁴):4、8 区間で −0.0576、−0.0135。0 に近づく。
- Wolfram Language のテスト `NonAbelian-su2-saddle-charge`:2⁴ の一定の磁束(4 区間で 2.0526、4 区間からの外挿で 1.9997、磁束を逆にして −2.0526、ゲージ変換、リストの引数)、電荷のない場(−0.0576)、結果のない引数。
  instanton は、4⁴ 以上の格子が要るので、参照実装だけで確かめた。
- 成り立つ条件と、確かめていないこと:
  - 等級:磁束の 2nn′ と、instanton の ±1 は、(49) の式とは別に分かっている値(A)。強さは 5。(49) の規格化と符号を、局所的な連続極限(v0.82.0)とは別に、格子全体の量で確かめたことになる。
  - instanton は、格子に切り取った配位である。境界で場は不連続で、それでも整数は 1 になった。境界の粗さの影響は調べていない。
  - 電荷が 0 と 1 の間で飛ぶ ρ は、中心の位置と格子に依るはずだが、1 通りしか見ていない(v0.85.0 で中心を動かした。位置に依り、格子の大きさには依らない。次の小節)。
    |q_h| > 1/2 に近い超立方体のある配位は、同論文の重みでは鞍点の近くだけで決まらないはずで、そこで「電荷」をどう読むかは調べていない。
  - ξ = − の面のある配位での電荷は試していない。SU(N)(N ≥ 3)は、まだない(Lüscher の構成との比較は v1.0.2。この節の「Lüscher の構成との比較」の小節)。
  - Wolfram Language のコードは、参照実装を 1 行ずつ行列の計算に移したもの(Python)と値が一致することを見ただけで、この文書を書いた時点では実行していない。

**非可換ゲージ群の Villain 化へ:instanton の中心の位置と、電荷の飛ぶ大きさ**(v0.85.0。`SU2InstantonLinks`。`reference/su2instanton_reference.py` で確認)

- **場**:v0.84.0 の instanton(特異ゲージ、η̄、周期的な像なし)で、中心 c を任意の位置に置く。link の閉じた形は v0.84.0 と同じ。
  中心を通る軸の上(b = 0)では A_μ = 0 で、閉じた形の極限を取る:中心を内側に含む link は −1(Θ → π。近づく向きに依らない)、それ以外は 1。
  中心が格子点の上にあるとき、その格子点の 8 本の link は 1 で、場は c について連続でない(近づく向きで link が違う)。
  `SU2InstantonLinks[dims, centre, rho]` は、この link を {x, μ} から 2×2 行列への association で返す(4 番めの引数 −1 で anti-instanton)。
  閉じた形は、一般の位置の中心((1.7, 1.4, 1.55, 1.9)、ρ = 0.8)で、順序つきの指数関数(2000 分割)と 9×10⁻⁹ で合う。
- **格子の大きさには依らない**:超立方体の位相は、その超立方体の 32 本の link だけで決まり、像を足していないので link は L に依らない。
  4⁴ と 6⁴ で、中心のまわりの超立方体の位相の差は 0。Q_s は ρ = 0.90、0.95 で、6⁴ が 0.0096、0.9974、4⁴ が 0.0097、0.9975。L に依るのは、切り取りによる整数からのずれだけである。
- **結果**(面はすべて ξ = +。ρ を大きい方から下げる。4⁴、8 区間の Q_s と、1 つの超立方体の位相の二分法から):

| 中心の位置 | 中心を共有する超立方体 | Q_s が 1 から 0 に飛ぶ ρ | そこで起こること |
|---|---|---|---|
| 超立方体の中心 | 1 | 0.908 | その超立方体の位相が π を通る(超立方体の整数 s_h が変わる所) |
| 立方体の中心 | 2 | 0.755 | 立方体の loop u_c(1/2) が −1 を通る(立方体の中への内挿が定まらない所)。2 つの超立方体の位相が、π ずつ飛ぶ |
| 面の中心 | 4 | 0.558 | 面の holonomy が −1 を通る(g₊ が定まらない所)。4 つの超立方体の位相が、π/2 ずつ飛ぶ |
| link の中点 | 8 | 飛ばない(試した ρ = 0.05 から 1.4 で Q_s = 1) | link は、どの ρ でも −1 |
| 格子点 | 16 | 試した ρ(0.2 から 2.0)のすべてで Q_s = 0 | 格子点から 0.1 離れると、ρ = 1.0 で Q_s = 1 |

- **数値**:
  - 超立方体の中心:位相(16 区間からの外挿)は、ρ = 0.90771 で −3.1412、0.90781 で +3.1412。v0.84.0 の「0.90 と 0.95 の間」を細かくしたもの。
  - 立方体の中心:Q_s(8 区間)は ρ = 0.7 で −0.0155、0.8 で +0.9881。2 つの超立方体の位相は、0.7 で −0.8470、−0.8480、0.8 で +1.9678、+1.9657。π を通らずに飛ぶ。
    位相の符号が変わるのは、ρ = 0.75508 と 0.75518 の間(16 区間)。立方体 {(2, 1, 1, 1), (2, 3, 4)} の tr u_c(1/2)/2 は、ρ = 0.75510 で最小で、その値は −1.0000000000。
    飛びの大きさ:その ρ の 0.002 下と上で、位相(32 区間からの外挿)は −0.9701 と +2.1582。差は 0.9957π。法線が方向 4 の立方体の中心でも、飛ぶ ρ は同じ(0.75508 と 0.75518 の間)。
  - 面の中心:面のまわりの 4 本の link は、同じ軸(σ₃)を持ち、角度は Θ = π/2 − arctan(1/(2r))/r、r² = ρ² + 1/4(閉じた形から。数値で 10⁻¹⁴)。
    面の holonomy は角度 4Θ の回転で、tr/2 = cos 4Θ(2×10⁻¹⁶)。4Θ = π となるのは ρ = 0.55802。位相の符号が変わるのは、0.55801 と 0.55811 の間(16 区間)。
    Q_s(8 区間)は ρ = 0.5 で −0.0009、0.6 で +1.0119。飛びの大きさ:0.002 下と上で −0.1826 と +1.3839。差は 0.9973 × π/2。
  - link の中点:Q_s(8 区間)は ρ = 0.05、0.1、0.2、1.0 で 1.0211、1.0209、1.0202、1.0065。ρ = 0.1 の 16 区間で 1.0050(1 との差は、区間の数の 2 乗に反比例して減っている)。
    ρ = 0.2 で、8 つの超立方体の位相は 0.776 から 0.832(2π/8 = 0.785)。面の 1 − tr/2 は、ρ = 0.05 で 1.9999 まで大きくなる(面が −1 に近づく)が、内挿は定まっている。
    ρ → 0 の極限は「1 本の link だけが −1」の場で、そこでは 6 つの面が −1 になり、ξ = + の内挿は定まらない。
  - 格子点:Q_s(8 区間)は、4⁴ の ρ = 0.2 から 1.4 で 0 から −0.0052、6⁴ の ρ = 1.0、1.5、2.0 で −0.0022、−0.0077、−0.0125。16 個の超立方体の位相は、ほぼ等しく、負(ρ = 1.0 で −0.098)。
    格子点から 0.1 だけ離した中心(link の上、面の上、立方体の上、超立方体の中の 4 通り)では、ρ = 1.0 で Q_s = 1.0075 から 1.0076。
  - 途中の位置(超立方体の中心から、立方体の中心、面の中心、link の中点、格子点へ向かう線分の上):飛びは、どれも 1 つの超立方体の位相が π を通ること。
    線分の 1/4、1/2、3/4、7/8 の所で、立方体へ 0.899、0.872、0.826、0.794、面へ 0.890、0.836、0.735、0.660、link へ 0.881、0.797、0.631、0.488、格子点へ 0.872、0.757、0.518、0.310。
    16 区間からの外挿による値で、精度は 0.0002 ほど(場に合わせた格子が ρ とともに不連続に変わるので、二分法の結果がその程度動く)。
  - 中心を共有する超立方体の位相は、積分の誤差の範囲で等しい(8 区間での幅:立方体 0.002、面 0.008、格子点 0.004、link 0.056)。
  - anti-instanton(η)では、位相の符号が逆になる(ρ = 1.2、中心のまわりの超立方体、8 区間で、10⁻⁹ まで)。
- **読み方**(確かめたのは、上の数値だけである):
  - 飛びの 3 つの形は、同論文の重みが鞍点を決めなくなる 3 つの場所にあたる。超立方体では |q_h| = 1/2(整数 s_h の 2 つの値が同じ重みになる。(9))、
    立方体では min tr u_c = −2(同論文は、そこで |ν_c|₊₊ = 0 を求めている。(54))、面では u_p = −1(ξ = + の内挿 g₊ が定まらない。(23))。
    この対応を、同論文が instanton の言葉で述べているかどうかは、確かめていない。
  - 中心が k 次元の cell の中心にあるとき、飛びは、その cell を共有する 2^{4−k} 個の超立方体に等分されている(k = 3 で π、k = 2 で π/2。数値で 0.5% 以内)。
  - 飛ぶ ρ は、超立方体の中心がいちばん大きく(0.908)、cell の次元が下がるほど小さい。電荷の飛ぶ所での、面の 1 − tr/2 の最大は、超立方体の中心で 0.22、立方体の中心で 0.50、面の中心で 2。
    どれも「面が 1 に近い」場ではない。
- **予想と結果**(`predictions.txt` は探索の作業場所にあり、レポジトリにない):
  当たったもの:格子の大きさに依らないこと。超立方体の中で、中心から離れると飛ぶ ρ が下がること(半分の所で 0.8 ほど、と書いた。実際は 0.872)。面の中心で ρ が小さくなること。
  外れたもの:立方体の中心で「Q_s が別の整数になる ρ の窓がある」(ない。内挿の定まらない所で 1 から 0 に飛ぶ。こちらは、ありうる場合の 1 つとして書いていた)。
  格子点で「小さい ρ まで 1 が続く」(どの ρ でも 0)。「飛ぶ所で、面の 1 − tr/2 の最大は 0.5 以上」(超立方体の中心で 0.22)。
  予想していなかったもの:位相が π、π/2 ずつ飛ぶこと。
- Wolfram Language のテスト:`NonAbelian-su2-instanton-links`(link の値、anti-instanton、ユニタリ性と行列式、軸の上の link、結果のない引数)、
  `NonAbelian-su2-instanton-phases`(5 つの位置での、中心の隣の超立方体の位相。飛びの前後の値)、`NonAbelian-su2-instanton-charge`(4⁴、ρ = 6/5、4 区間で 1.0136)。
- 成り立つ条件と、確かめていないこと:
  - 等級:面の中心の ρ = 0.55802 は、内挿を使わない閉じた形で、位相の飛ぶ場所と合う(A)。立方体の 0.7551、超立方体の 0.908、途中の値、飛びの大きさ、link と格子点での値は、数値から読んだもの(C)。強さは 5。
  - 面はすべて ξ = +。ξ = + の内挿が定まらない所の近くで、ξ = − を選んだ場合の値と、重みを入れたときにどちらが選ばれるかは、調べていない(面の中心で ξ = − を選んだ場合は、v0.86.0。次の小節)。
  - 特異ゲージの場を切り取った配位だけである。正則ゲージの場、周期的な像を足した場は試していない。中心は、cell の中心と、超立方体の中心からの 4 本の線分の上だけ。
  - 格子点での Q_s = 0 は、「格子点の 8 本の link を 1 とする」取り決めの下での値である。
  - instanton が格子を抜ける大きさについての文献の値(Lüscher の構成など)とは、比べていない(Lüscher の構成が定まらなくなる大きさは、v1.0.2 で 2 つの位置について計算した。この節の「Lüscher の構成との比較」の小節)。飛ぶ大きさでの Wilson 作用は、v1.0.10 で計算した(この節の「電荷の飛ぶ大きさでの instanton の Wilson 作用」の小節)。
  - Wolfram Language のコードは、Python に 1 行ずつ移したもの(2×2 の複素行列)が、参照実装(四元数)から取ったテストの期待値を再現することを見ただけで、この文書を書いた時点では実行していない。

**非可換ゲージ群の Villain 化へ:面の第 2 の内挿でつながる 2 つの電荷と、立方体の特異な所のまわりの位相**(v0.86.0。新しい関数はない。`reference/su2secondway_reference.py` で確認)

- **設定**:v0.85.0 の、中心が面 p₀ の中心にある instanton(4⁴)。面をすべて ξ = + で内挿すると、Q_s は ρ > 0.55802 で 1、それより下で 0 で、その ρ では p₀ が −1 になり、ξ = + の内挿は定まらない。
  p₀ は 1 つの軸のまわりの角度 4Θ の回転で、4Θ は ρ とともに 0 から π(ρ = 0.55802)を通って 2π まで増える。4Θ < π のときの軸を t と書く(面 {(2, 2, 1, 1), (3, 4)} では t = (0, 0, 1))。
  p₀ だけを第 2 の方法(ξ = −、向き k̂)で内挿する:1 から −1 まで k̂ に沿って進み、−1 から u_p まで測地線で進む((24))。変わるのは、p₀ を含む 4 つの超立方体の位相だけである。
  Q_s(k̂) は、その 4 つの位相(16 区間からの外挿)と、残りの 252 個の位相(p₀ の内挿に依らない。8 区間)の和を 2π で割ったもの。
- **結果**(予想を先に書いた):
  - k̂ = +t:試した ρ(0.1 から 1.6)のすべてで Q_s = 0(0.0000 から 0.0034)。ξ = + の、小さい ρ の側の値が、ρ = 0.558 を越えて続く。
    4Θ > π では、道は −1 を越えて同じ向きに u_p まで進み、4Θ < π では、−1 まで進んで戻る
    (t に沿った角度は、y = 1/4、1/2、3/4、1 で、ρ = 0.5 のとき 1.571、3.142、2.972、2.802、ρ = 0.6 のとき 1.571、3.142、3.254、3.367)。
  - k̂ = −t:試した ρ のすべてで Q_s = 1(ρ = 0.1、0.15 で 1.0159、0.9961、ρ = 0.2 から 1.6 で 1.0000 から 1.0035)。ξ = + の、大きい ρ の側の値が、小さい ρ まで続く。
  - 面が −1 になる ρ = 0.55802 では、ξ = + には結果がないが、第 2 の方法は定まっていて、Q_s は 0.0009(+t)、1.0009(−t)。
  - 2 つの枝の差:4 つの位相の和は、k̂ = −t の方が 2π 大きい(2π との比は 0.99996 から 1.00000)。p₀ が面 (3, 4)、(1, 2) にあるときは、4 つとも π/2 ずつ大きい(1.5706 から 1.5708)。
    面 (2, 3) では 1.6464、1.4952、1.4952、1.6464 で、等分ではない(和は 2π)。
  - p₀ を 6 つの面のどれに置いても同じ(ρ = 0.5、0.6。Q_s は、ξ = + で 0.0006 と 1.0010〜1.0011、k̂ = +t で 0.0006〜0.0008 と 0.0010〜0.0011、k̂ = −t で 1.0005〜1.0006 と 1.0010〜1.0011)。
    p₀ が面 (1, 2)、(1, 3)、(2, 3) にあるとき、p₀ は立方体の底か上の面になり、その立方体の中への内挿は、混ざった種類((39)、(43))になる。
  - ほかの向き(k̂ が +t から角度 ϑ。t と直交する 2 つの向きへ傾けて、同じ値):Q_s は、ρ = 0.5 で ϑ ≤ 145° が 0、ϑ ≥ 150° が 1。ρ = 0.6 で ϑ ≤ 135° が 0、ϑ ≥ 140° が 1。
    飛びは、1 つの超立方体の位相が π を通ることである(ρ = 0.5:145° で −2.866、150° で +3.075)。内挿の定まらない所ではない。
  - ゲージ変換(k̂ も一緒に回る)で、4 つの位相(8 区間)は 1.4×10⁻¹⁶ しか変わらない。
- **読み方**:ξ = + が、特異な ρ の両側で与える 2 つの値(0 と 1)は、ξ = − の 2 つの向きの上では、どの ρ でも両方ある。鞍点での電荷は、link だけでなく、面の変数(ξ_p、k̂_p)にも依る。
  同論文の重み W₂(tr u_p, ξ_p) は、ξ = − を u_p = 1 で、ξ = + を u_p = −1 で 0 にする((14))。p₀ は ρ → 0 でも ρ → ∞ でも 1 に近づくので、両端では ξ = + の値(0 と 1)が選ばれ、
  ρ = 0.558 の近くでは ξ = − の 2 つの枝が両方効くことになる。重みを入れた計算はしていない。
- **立方体の特異な所のまわりの位相**(面はすべて ξ = +。|ν_c| の形に関わる):中心を (c₁, 3/2, 3/2, 3/2) に置く。立方体 {(2, 1, 1, 1), (2, 3, 4)} の loop u_c(1/2) は、(ρ, c₁) = (0.7551, 2) で −1 になる(v0.85.0)。
  (ρ, c₁) の平面で、この点のまわりを 1 周すると(半径 0.02 の円の 12 点。16 区間からの外挿)、超立方体 (1, 1, 1, 1) の位相は −2π、(2, 1, 1, 1) の位相は +2π 変わる(巻き数 −1.000000、+1.000000。半径 0.05 でも同じ)。
  24 点で見ると、位相は円の上の角度にほぼ比例して変わる。
  2 + min_y tr u_c(y) は、この点からの距離の 2 乗で増える:ρ の向きに 0.01、0.02 離れて 0.003123、0.012312(比 3.94)、c₁ の向きに 0.003198、0.012772(比 3.99)。
  v0.85.0 の「立方体の中心で位相が π 飛ぶ」は、この渦の中心を直線で通ることにあたる。
  読み方(ここでの推論で、確認ではない):立方体の位相 e^{iα⁽⁰⁾} は、内挿の定まらない所(余次元 2)のまわりで 1 回巻く。同論文は、そこで |ν_c| → 0 を求めている((11)、(54))。
  ν_c = |ν_c| e^{iα⁽⁰⁾} が複素数の関数としてなめらかであるには、|ν_c| が距離に比例して 0 になればよい。√(2 + min tr u_c) に比例する形はそうなり、2 + min tr u_c の 1 次の形は、距離の 2 乗で 0 になる。
  同論文は、重みの詳しい形は基本的な考察からは決まらず、数値的に最適化するものとしている。なめらかさが要るかどうかは、ここでは分からない。
- **予想と結果**:当たったもの:k̂ = +t で 0、−t で 1 が、どの ρ でも続くこと。巻き数が ∓1 であること。外挿からの和が整数から 0.02 以内であること(最大は ρ = 0.1 の 0.016)。
  外れたもの:ほかの向きでの飛びは「立方体の中への内挿の定まらない所」で起こると書いたが、1 つの超立方体の位相が π を通る所だった。飛ぶ角度も、π/2 の近くではなく、135° と 150° の間だった。
- Wolfram Language のテスト:`NonAbelian-su2-instanton-second-way`(面 (3, 4) の ρ = 1/2、3/5 と、面 (1, 2) の ρ = 3/5 で、k̂ = ±t の位相(8 区間)。8 区間からの外挿で、2 つの枝の位相の差が π/2 から 0.003 以内)。
  新しい関数はない。Kernel の変更は、先頭のコメントの参照実装の一覧だけ。
- 成り立つ条件と、確かめていないこと:
  - 等級:2 つの枝の位相の和の差が 2π であること(整数性)と、6 つの面で同じ Q_s になること(格子の回転)は、(24)、(39)、(43) の式とは別の原理による(A)。Q_s が ρ に依らず 0、1 であること、ϑ での飛び、巻き数、距離の 2 乗は、数値から読んだもの(C)。強さは 5。
  - ξ = − にしたのは p₀ の 1 枚だけである。複数の面を ξ = − にした場合は、まだ見ていない。ξ = − の面を持つ立方体の中への内挿が定まらない所((55)〜(57))は、v0.87.0(次の小節)。
  - 残りの 252 個の超立方体は 8 区間の値で、Q_s の整数からのずれ(ρ ≥ 0.2 で 0.0035 まで)は、主にそこから来る。
  - 巻き数は、(ρ, c₁) の 1 つの平面の、1 つの点のまわりだけ。|ν_c| についての文は推論で、著者には確かめていない(v1.0.3 で、この推論を数値で試した。この節の「|ν_c| が 0 になる速さ」の小節)。
  - Wolfram Language のテストは、Python に 1 行ずつ移したものが期待値を再現することを見ただけで、この文書を書いた時点では実行していない。

**非可換ゲージ群の Villain 化へ:立方体の中への内挿が定まらない所((54)〜(57))と、そのまわりの位相**(v0.87.0。新しい関数はない。`reference/su2singular_reference.py` で確認)

- **同論文の一覧**:立方体の中への内挿の関数 h が定まらない所で、同論文は |ν_c| = 0 を求める。u_c(y) を立方体の高さ y での loop、k̂₁、k̂₂ を底と上の面の向き(第 2 の方法、ξ = − で内挿するとき)、t̂ を u_c(1/2) の軸として、

  | 種類(底, 上) | h が定まらない所 | 式 |
  |---|---|---|
  | (+, +) | ある y ∈ [0, 1] で u_c(y) = −1 | (54) |
  | (−, −) | ある y ∈ [0, 1] で u_c(y) = +1。k̂₁ が(底に運んだ)k̂₂ と反対 | (55) |
  | (−, +) | ある y ∈ [0, 1] で u_c(y) = +1。ある y ∈ [1/2, 1] で u_c(y) = −1。k̂₁ が t̂ と反対 | (56) |
  | (+, −) | ある y ∈ [0, 1] で u_c(y) = +1。ある y ∈ [0, 1/2] で u_c(y) = −1。(底に運んだ)k̂₂ が t̂ と反対 | (57) |

  どの項目も余次元 2 で(u_c(y) = ∓1 は 3 つの条件で、y を選べる分を引く。向きが反対であることは 2 つの条件)、場の 2 次元の族の中では点で起こる。v0.86.0 では、(+, +) の立方体の u_c(1/2) = −1 のまわりで、位相が 1 回巻くことを見た。ここでは、一覧の各項目を実際に作って、巻く回数を数える。
- **設定**:2⁴ のテスト用の場(link の角度は 1.6 まで。面はすべて ξ = +)。立方体 c = {(0, 0, 0, 0), (1, 2, 3)}、底の面 {(0, 0, 0, 0), (1, 2)}、上の面 {(0, 0, 1, 0), (1, 2)}。c をはさむ超立方体は (0, 0, 0, 0) と (0, 0, 0, 1)。
  ξ = − にする面の向きは、決めたベクトル(底は (0.3, −0.5, 0.8)、上は (−0.6, 0.2, 0.7) を規格化したもの)。横の面は ξ = + のままなので、u_c(y) は種類に依らない。
  立方体の link を 1 本、exp(i v·σ) 倍にして、u_c(y*) = −1 または +1 になる v* を Newton 法で求める(y* = 1/4 では底の link {(0, 1, 0, 0), 1}、y* = 3/4 では上の link {(0, 1, 1, 0), 1}。4 つとも |u_c ∓ 1| ≤ 8×10⁻¹⁶)。
  そういう v は 1 本の曲線をなす(y ごとに 1 点)。v* を通ってその曲線を横切る平面の円(半径 0.05、12 点)の上で、2 つの超立方体の (49) の位相(8 区間からの外挿)が巻く回数を数える。
  向きの条件は、述べた向きから角度 0.3 だけ離れた向きの円(8 点)で数える。角度 1.0 までの場では、link 1 本の変形で u_c(3/4) = −1 にできなかったので、1.6 までの場を使った。
- **結果**(予想を先に書いた)。「1 回」は、(0, 0, 0, 0) の位相が −1 回、(0, 0, 0, 1) の位相が +1 回(またはその逆)巻くこと。「なし」は、どちらも巻かないこと。

  | 種類(底, 上) | u_c(1/4) = −1 | u_c(3/4) = −1 | u_c(1/4) = +1 | u_c(3/4) = +1 | 向きが反対 |
  |---|---|---|---|---|---|
  | (+, +) | 1 回 | 1 回 | なし | なし | |
  | (−, −) | なし | なし | 1 回 | 1 回 | 1 回 |
  | (−, +) | なし | 1 回 | 1 回 | なし(一覧にはある) | 1 回 |
  | (+, −) | 1 回 | なし | なし(一覧にはある) | 1 回 | 1 回 |

  向きそのもの(反対でない方)のまわりでは、どの種類でも巻かない。
  - 位相が巻く所は、すべて同論文の一覧にある。一覧にない所((+, +) の u_c = +1、(−, −) の u_c = −1、混ざった種類で ξ = − の面の側の半分の u_c = −1、向きそのもの)では、巻かない。
  - 一覧にあって位相が巻かない所が 1 つある:混ざった種類の、ξ = + の面の側の半分((−, +) では y ∈ [1/2, 1]、(+, −) では y ∈ [0, 1/2])の u_c(y) = +1。
    その半分では、h は 2 つの方法をつなぐ関数 g̃((41))である。(41) で u = 1 とすると、g̃ は 1 から軸に沿って出て、同じ道を戻る(半分の端の高さを除く)。u = 1 には軸がないので h は定まらない(一覧にあるのはこのため)が、道の掃く面はない。
    その所のまわりの半径 0.1、0.05、0.025 の円の上で、位相の最大と最小の差は、(−, +) で 0.249、0.125、0.065、(+, −) で 1.196、0.667、0.344(16 区間からの外挿。半径を半分にすると 0.50 から 0.56 倍)。
    一覧にない所のまわりでも同じように小さくなる((+, +) の u_c(1/4) = +1 で 0.090、0.045、0.023)。位相は、そこで連続に見える。
    これは同論文の条件(h が定まらない所で |ν_c| = 0)と矛盾するものではない。位相だけを見ると、その 1 つの項目では巻かない、ということである。
  - 近くにある別の項目:(+, −) では、u_c(3/4) = −1 の v* から距離 0.039 の所に、一覧の別の項目(底に運んだ k̂₂ が t̂ と反対)がある。半径 0.05 の円はそれを含んで 1 回と数え、半径 0.03 の円(16 区間からの外挿)は含まず、巻かない。
    表の (+, −) の u_c(3/4) = −1 は、半径 0.03 の値である。
  - 細かくしても同じ(引数 `long`):16 個とも、半径 0.03、16 区間からの外挿で同じ回数。向きは、角度 0.15、16 点で同じ回数。等間隔の 8 区間でも同じ回数になる(テストはこれを使う)。
- **読み方**(ここでの推論で、確認ではない):v0.86.0 で、位相が 1 回巻く所では、ν_c = |ν_c| e^{iα⁽⁰⁾} がなめらかであるために |ν_c| が距離に比例して 0 になればよい、と書いた。
  同じことが、(54) だけでなく (55)〜(57) の各項目にもあてはまる(向きの条件では、距離にあたるのは、反対の向きからのずれの角度)。ただし、g̃ の半分の u_c = +1 では位相が巻かないので、この議論からは |ν_c| = 0 は出てこない。
  同論文は、そこでも |ν_c| = 0 を求めている(h が定まらないため)。それが、位相の連続性のほかに何のために要るかは、ここでは分からない。
- **予想と結果**:当たったもの:(+, +) と (−, −) のすべて。混ざった種類の、g₋ の半分の u_c = ±1 と、g̃ の半分の u_c = −1、向き。巻くときは、2 つの超立方体で逆向きであること。
  外れたもの:混ざった種類の、g̃ の半分の u_c = +1 で「1 回」と書いたが、巻かなかった(2 件)。(41) の式を u = 1 で見れば分かることを、一覧だけから予想していた。
- Wolfram Language のテスト:`NonAbelian-su2-cube-singular-places`(9 個の巻き数。等間隔の 8 区間、円の上の 8 点、入力は 6 桁に丸めた数。
  (−, +) の底の向きを t̂ の反対のまわり(2 つの超立方体で 1、−1)と t̂ のまわり(0)、(−, −) の上の向きを、底の向きと反対になる向きのまわり(−1)、(+, +) の u_c(1/4) = −1(−1)、
  (−, +) の u_c(1/4) = +1(−1)、u_c(3/4) = +1(0)、u_c(1/4) = −1(0)、u_c(3/4) = −1(−1)。場の円の半径は 0.1)。新しい関数はない。Kernel の変更は、先頭のコメントの参照実装の一覧だけ。
- 成り立つ条件と、確かめていないこと:
  - 等級:巻く所が同論文の一覧と合うことは、同じ論文の式((23)、(24)、(34)、(35)、(39)、(41)、(43)、(49))を実装したものが、同じ論文の一覧を再現する、という確認である(B)。式か一覧の読み違いがあれば、合わない。
    2 つの超立方体で逆向きに巻くことは、位相の和が 2π の整数倍であること(v0.84.0)と合う(A。ほかの 14 個の超立方体が巻かないとして)。巻く回数そのものと、巻かない所での連続性は、数値から読んだもの(C)。強さは 5。
  - 1 つの場(2⁴)、1 つの立方体、向きは 1 組、高さは 1/4 と 3/4 だけである。関数の継ぎ目の高さ(y = 0、1/2、1)での u_c = ±1 は見ていない。
  - 巻く回数は、円の上の 8 点か 12 点(細かい方で 16 点)での位相の差が π より小さいとして数えた。ほかの 14 個の超立方体の位相は追っていない。
  - 「連続に見える」は、3 つの半径での差から読んだもので、微分できるかどうかは見ていない(v1.0.3 で見た。この節の「|ν_c| が 0 になる速さ」の小節)。
  - |ν_c| についての文は推論で、著者には確かめていない。
  - Wolfram Language のテストは、Python に 1 行ずつ移したものが期待値を再現することを見ただけで、この文書を書いた時点では実行していない。

**非可換ゲージ群の Villain 化へ:(49) を、軸の入れ替えと反転で書いた場合**(v0.88.0。新しい関数はない。`reference/su2axes_reference.py` で確認)

- **問い**(段階 3.3-g):(49) は、立方体 c(n + 1̂, 1) を特別に扱う形で書かれている。別の立方体で書いた式と一致するかどうかは、同論文に書かれていない。
  同論文の線 R((45)、(46))のままでは、別の立方体を選ぶことはできない:R_{n,μ;ν} は ν より上の向きの座標にしか依らず、いちばん下でない向きを横切る線を、下の向きの座標が 0 でない点に作るには、幅の途中までの帯が要るが、関数 g、h はそれを与えない((45)〜(48) の読み方からの判断)。
  計算できるのは、向きの役割を変えた式である。4 つの軸の符号つきの置換 g = (d, s)(384 通り)について、「版 g」を det(g) ×[座標 x′_i = s_i x_{d_i} で書いた場に (49) を使った値]とする。「役割 i」は、同論文の向き i の役をする向き。面はすべて ξ = +。
  `SU2SaddlePhase` は d₁ < d₂ < d₃ < d₄ のリストだけを取るので、Wolfram Language では場の方を書き換える(参照実装の関数はどの順序のリストも取り、書き換えた場での値と丸めまで一致する)。
- **結果**(予想を先に書いた。3 つが外れた):
  - **超立方体ごとの値は、版に依る。** テスト用の場(2⁴、link の角度が 1.0 まで)の原点の超立方体で、24 通りの順序は 24 通りの値になる(−0.104 から +0.342。同論文の順序 1, 2, 3, 4 は +0.274、2, 1, 3, 4 は +0.290。値どうしは 0.0013 以上離れている)。384 通りの版では −0.215 から +0.469。
  - 値を変えない反転は 2 つ:役割 1 の反転(区間の数に依らず、丸めまで)と、役割 4 の反転(区間を増やした極限で。差は、8 等分の区間で −0.0086、16、32 区間からの外挿で −5×10⁻⁶、−3×10⁻⁷)。役割 2、3 の反転は値を変える(+0.035、−0.347)。
    384 通りは、4 つずつの 96 組に分かれる(組の中の幅は、16 区間からの外挿で 1.1×10⁻⁴ 以下)。
  - **可換な link でも、値は版に依る**(予想は外れた)。link を exp(i a σ₃) とすると W = 0 で、P の極限は面の角度の 2 次形式になる((45)〜(49) を角度で書いて積分した閉じた形。数値積分と 6×10⁻⁹ で一致)。φ_ab(m) を面 {m, {a, b}} の角度として、
    (dα⁽⁰⁾)_h = P₂ + P₃、 P₃ = (1/4π) [φ₃₄(n) + φ₃₄(n + 1̂)] [φ₁₂(n + 3̂) + φ₁₂(n + 3̂ + 4̂)]、 P₂ = −(1/2π) [J(B, C) + J(A, C) − J(A, B)]、 J(X, Y) = Q_X P_Y − P_X Q_Y。
    立方体 {m, (α, β, γ)} について Q = [φ_αβ(m) + φ_αβ(m + γ̂)]/2、P = φ_αγ(m) + [φ_αβ(m + γ̂) − φ_αβ(m)]/2 で、A は {n, (2, 3, 4)}、C は {n + 1̂, (2, 3, 4)}、B は {n + 2̂, (1, 3, 4)}。
    f₁₂ f₃₄ の項は、平行な 4 枚の面のうち決まった 2 枚ずつの平均の積で、役割 1、4 の向きについては 2 枚の平均、役割 2、3 の向きについては片側の面を使う。面の角度が超立方体の中で一定なら、(f₁₂ f₃₄ − f₁₃ f₂₄ + f₁₄ f₂₃)/π(v0.82.0 の式)になる。
    384 通りの版は、48 通りの 2 次形式になる(整数の場での厳密な計算。可換な link では、順序を逆にして役割 2、3 を反転した版も同じ値になる。テスト用の非可換な場では、同じ値にならない:0.30196 と 0.27413)。
    384 通りの平均は、角度の多重線形な内挿の式(平行な 4 枚の面すべての平均の積。(1/2π)∫F∧F)に、厳密に等しい。
  - **どの版も、境界の 8 つの立方体の項の和である**((73)。同論文は (49) について述べ、(53) の証明に使っている)。確かめ方:境界の立方体を共有しない 2 本の link を変えると、位相の変化は、1 本ずつ変えたときの変化の和になる(mod 2π)。
    共有しない対では、差は 0.00014 以下(16 区間からの外挿。1 本ずつの変化は −0.097、−0.111)。同じ立方体の中の対では 0.033、0.061。可換な link の 2 次形式では、共有しない link の対 112 組に項がない(厳密)。
    したがって、2 つの版の差は立方体ごとの項の和で、閉じた格子での和は等しい:16 個の超立方体の和は、試した 3 つの版のどれでも 0 に近づき((53)。0.0002 以下)、版の差の和も 0 に近づく(−0.0002、−0.0001)。1 つの超立方体での差は 1.24 まである。
  - 大きさ:版の間の差は、link の角度の 2 乗の程度で、位相そのものと同じ次数である(角度を s 倍の大きさにした場で、差/s² は s = 0.125、0.25、0.5 で 0.078、0.070、0.051)。
  - なめらかな場(v0.82.0 の場。一辺 a の超立方体):どの版も、(1/4π)∫tr F∧F との比が 1 に近づく。a の 1 次の項があり、その符号は、役割 2、3 を両方反転すると変わる((比 − 1)/a は a = 0.025 で +0.95 と −1.00)。384 通りの平均には、a の 1 次の項がない(平均 − 1 は −1.07×10⁻²、−2.38×10⁻³、−5.89×10⁻⁴)。
  - instanton:中心が超立方体の中心にあるときは、場が対称なので、どの版も同じ値になる(電荷 1.00338)。中心を超立方体の中のほかの点 (1.7, 1.6, 1.55, 1.8) に置くと、電荷の飛ぶ大きさは、4 つの版で 0.82485 から 0.82504 の間にある(区別できる限界に近い)。
- **読み方**:(49) の値は、超立方体ごとには、軸の順序と向きの取り方に依る。依らないのは、閉じた格子での和(mod 2π)と、なめらかな場での極限である。(73) の言葉では、立方体ごとの項 X_c(同論文は、おおよそ Chern–Simons 位相の鞍点 α_c⁽⁰⁾ にあたるとしている)が取り方に依り、(dα⁽⁰⁾)_h はその和として変わる。
  経路積分 (16) の中では、取り方を変えることは ν_c の位相を立方体ごとの量だけ変えることにあたり、超立方体ごとの電荷 q_h は、全体の和に効かない項だけ変わる(ここでの推論。重みを入れた計算はしていない)。位相が ±π を越える超立方体があると、鞍点での電荷 Q_s は取り方によって変わりうる。
  v0.82.0 で見た「a の 1 次の補正」は、この取り方に依る部分で、可換な場にもある(面の角度が一定でないとき)。
  可換な場の式と、Operadica の cup 積の規約との対応は、v0.89.0(次の小節)。
- **予想と結果**:当たったもの:リストと、書き換えた場の一致。どの版も立方体の項の和であること(最初の計算の後で、(73) から書き直した予想)。閉じた格子での和。なめらかな場での符号の反転と、平均。
  外れたもの:(1)「可換な link では 384 通りすべてが同じ値で、平行な 4 枚の面の平均の積になる」。(2)「16 通りの反転は、どれも値を変えない」(変えないのは 2 つ)。(3)「最初の 2 つの役割を入れ替えても値は変わらず、24 通りの順序は 12 通りに分かれる」(24 通りすべてが違う)。
  3 つとも、「(49) の値は、面と立方体の中に内挿したもの(全幅の帯)だけで決まり、その内挿は向きの順序にほとんど依らない」という推論から出したもので、その推論が誤りだった。(49) は立方体ごとの項((74))の和で、その項は全幅の帯だけでは決まらない。
  はじめに書いた「立方体の項の和になるのは版の差だけで、位相そのものはそうならない」も誤りだった。
  もう 1 つ:`SU2SaddlePhase` がどの順序のリストも取ると思い込んでいた。取るのは増加するリストだけで、テストを Python に 1 行ずつ移したときに分かった(ローカルに書き込む前に直した)。
- Wolfram Language のテスト:`NonAbelian-su2-saddle-direction-lists`(軸を付け替えた場での位相(4 区間)を 4 つのリストで。役割 1 を反転した場で、像の超立方体の位相が符号だけ変わること(10⁻¹² 以内)。可換な link の閉じた形(2 つのリスト。10⁻⁹ 単位)と、8 区間からの外挿との差が 10⁻⁶ 以内。
  2 本の link を変えたときの差が、立方体を共有しない対で 0.0005 以内(参照実装で 0.00008)、共有する対で 0.03 より大きいこと(0.0423))。新しい関数はない。Kernel の変更は、`SU2SaddlePhase` の usage に足した 2 つの文と、先頭のコメントの参照実装の一覧だけ。
- 成り立つ条件と、確かめていないこと:
  - 等級:(73)(立方体の項の和)は同論文が述べる性質で、ここでの確かめ方((49) の数値積分で 2 本の link を変える)は、同論文の導出とは別の道である(A)。可換な閉じた形は、(45)〜(49) を角度で書き直したもの(B。導出は Claude による)。
    版による値の違い、96 組、48 通り、平均、a の 1 次の項は、数値と厳密な計算から読んだもの(C)。強さは 5(48 通りと平均は、整数の場 4 つでの厳密な計算)。
  - 面はすべて ξ = +。ξ = − の面のある場では、反転で第 2 の方法の道の向きが変わるので、役割 1、4 の反転が値を保つかどうかも分からない。
  - 版による違いを見たのは、テスト用の場の 1 つの超立方体(384 通り)と 16 個の超立方体(3 つの版)、なめらかな場 1 つ、instanton の 2 つの位置。96 組が互いに違うことは、値が離れていること(1.1×10⁻⁴ 以上)で見ただけで、近い組は精度の限界にある。
  - 「同論文の線のままでは別の立方体を選べない」は読み方からの判断で、著者には確かめていない。経路積分についての文は推論。
  - Lüscher の構成の電荷密度が、同じように向きに依るかどうかは調べていない(段階 3.2)(v1.0.2:格子点ごとの密度は、標準の線の順序に依る。超立方体ごとの量は依らない。軸の入れ替えと反転は試していない。この節の「Lüscher の構成との比較」の小節)。
  - Wolfram Language のテストは、Python に 1 行ずつ移したものが期待値を再現することを見ただけで、この文書を書いた時点では実行していない。

**非可換ゲージ群の Villain 化へ:可換な link での (49) と cup 積、Chen の U(1) の式 (24)〜(26)**(v0.89.0。新しい関数はない。`reference/su2abelian_reference.py` で確認)

- **問い**(段階 3.1):1 つは、Chen(arXiv:2406.06673。以下 C)の 2.2 節の U(1) の式を、Villain の層の関数で書くこと。もう 1 つは、v0.88.0 で求めた、可換な link での (49) の極限(面の角度の 2 次形式)と、Lattice の層の cup 積(16 通りの規約 `DisplacedCup[ε]`)との関係。
- **C の 2.2 節の変数と、この層の関数**:
  - C の磁束 f = da + 2πs は、`VillainField[a, n]` の曲率 da − 2πn である(s = −n)。
  - (25) の Chern–Simons 密度 C_c = (1/2π)(a∪da + a∪2πs + 2πs∪a) は、`VillainConnection[DeligneProduct[A, A]]` と同じ式である。
  - (24) の I_h = (f/2π ∪ f/2π)_h は `Cup[F, F]/(4π²)` で、`VillainThetaTerm[2][A]` にあたる。脚注 22 の cup 積(超立方体の 6 組の面。面の中心が (x̂ + ŷ + ẑ + τ̂)/2 だけずれる)は、面の組が `Cup`(`DisplacedCup[{1, 1, 1, 1}]`)と同じである。
  - (25)「ds = 0 のとき I_h = (dC)_h/2π + (s∪s)_h」は、Deligne 積の曲率の式(テスト `Villain-Deligne-product-curvature`)である。(26)「閉じた格子で Σ I_h = Σ (s∪s)_h は整数」は、テスト `Villain-topological-charge` の整数にあたる(4 次元トーラスでは偶数で、磁束 z の Pfaffian の 2 倍)。
  - `VillainChernSimons[k]` は、この接続の k/2 倍から作る。(27) の水準 k との対応は、式の形を比べただけである。
  - 分数での確認:16 通りの規約のどれで書いても、(25) はすべての超立方体で成り立つ(2⁴ と 3⁴。どの規約も Leibniz 則を満たすため)。Σ I_h = Σ (s∪s)_h = 2 Pf(z)(z によって 2 と −12)。
- **結果**(予想を先に書いた。1 つが外れた)。f は面の角度で、link の角度 a から f = da − 2πn(n は da/2π に最も近い整数)で作る。試した場では dn = 0。
  - **(49) は、16 通りの cup 積のどれでもなく、その線形結合でもない**(整数の場 40 個での厳密な計算。1 つの 2-cochain については ε と −ε が同じ値を与えるので、16 通りは 8 通りの形で、階数は 7)。面の角度が超立方体の中で一定なら、すべてが一致する。
  - **16 通りの平均は、多重線形な内挿の式である**:(1/2π) × 平均 = (1/π)(F̄₁₂ F̄₃₄ − F̄₁₃ F̄₂₄ + F̄₁₄ F̄₂₃)。F̄ は平行な 4 枚の面の平均。超立方体の 32 本の link の角度の 2 次形式としての恒等式(link の 528 組の対すべて)。v0.88.0 では、384 通りの版の平均がこの式だった。
  - **(49) と平均の差は、立方体ごとの項の coboundary である**:

    (dα⁽⁰⁾)_h = (1/2π) [ 16 通りの平均の (f ∪_ε f)_h − (dM)_h ]、 M(c) = m_αβ(c) m_βγ(c)。

    c は向き α < β < γ の立方体、m_αβ は c の 2 枚の αβ 面の角度の平均、m_βγ は 2 枚の βγ 面の角度の平均。v0.88.0 の閉じた形 P₂ + P₃ との、2 次形式としての恒等式(厳密)。
    立方体の 2 つの平均の積(6 通り × 立方体の向き 4 通り)の中では、重みは一意に決まる(m_αβ m_βγ が −1、ほかは 0)。
  - **平均と `Cup` の差も coboundary である**:平均の (f ∪_ε f)_h = (f∪f)_h + (dN)_h、 N(c) = (−m_αβ d_αγ + m_αγ d_αβ + m_βγ d_αβ)/2。d_αβ は、c の 2 枚の αβ 面の角度の差(γ の向きに進んだ方から、手前を引く)。
    閉じた 2-cochain についての恒等式(32 本の link の 2 次形式として厳密。テストでは記号的な基点で検査するので、4 次元のどの格子でも成り立つことの検査になる)。「別の面の平均と差の積」の中で、N は 6 個の重みを除いて決まる(試した場で。面ごとの項 c_αβ f_αβ² の coboundary がこの形になり、面の向きは 6 通りある)。
  - 合わせると (dα⁽⁰⁾)_h = (1/2π)(f∪f)_h + (dG)_h、 G = (N − M)/2π。G は立方体の面の角度だけで書けるので、ゲージ不変である。
    M の形だけ(平均どうしの積)でも、N の形だけ(平均と差の積)でも、(49) と `Cup` の差は書けない(厳密な計算で、解がない)。
  - **向きの順序への依存(v0.88.0)は、すべて M にある**:リスト d については、平均の前に d の符号がつき、M は立方体の向きを役割の順に並べて作る(M = m(1 番目, 2 番目) m(2 番目, 3 番目))。24 通りのリストで確かめた(12 個の場。3 つのリストでは恒等式として)。
  - **数値**(SU(2) の関数との比較):2⁴ の磁束 (1, 1) に雑音 0.3 sin(…) を加えた可換な場(面の角度は 2.37 まで。n = −1 の面が 8 枚。dn = 0)で、W = 0、P は 16 個の超立方体すべてで上の式と合う。
    差の最大は、4、8 区間からの外挿で 2.4×10⁻⁴、1.5×10⁻⁵、16、32 区間からで 9.1×10⁻⁷、5.7×10⁻⁸(区間を 2 倍にするごとに約 1/16。mod 2π を取らなくても同じ)。
    式の和/2π は 2(丸めまで)で、Σ (n∪n) = 2 と等しい((26))。P の和/2π は 1.99998(8 区間から)。超立方体ごとには、式と (1/2π)(f∪f)_h は 0.35 まで違う(|dM|/2π は 0.14 まで、|dN|/2π は 0.23 まで)。磁束 (1, −1) では、和は −2。
    v0.88.0 の可換な場(磁束なし)の原点の超立方体では、式は +0.013200397250 で、8 区間からの外挿との差は 1.2×10⁻⁷。
- **(25) に入れると**:(dα⁽⁰⁾)_h/2π = d(C + G)_h/2π + (s∪s)_h。これは、Zhang–Chen の (7) q_h = (dα)_h/2π + s_h と同じ形で、α の所に C + G が、s_h の所に (s∪s)_h がある。2 つの式の形を比べただけで、それ以上のことは言っていない。
- **読み方**:
  - 可換な link では、(49) は多重線形な内挿の式から、立方体ごとのゲージ不変な項 M の coboundary だけずれる。v0.88.0 で見た、軸の順序と向きへの依存は、この M のことである。M は、立方体の 3 つの向きのうち、まん中の向きを共有する 2 組の面の平均の積。
  - (dα)_h の段階では、Zhang–Chen の立方体の位相の鞍点は、可換な link で、C の Chern–Simons 密度 C_c にゲージ不変な項 G_c を足したものと同じ値を与える。α_c そのものの比較ではない(閉じた項の分は決まらない)。
  - C の脚注 22 は、cup 積の取り方は一意でないが、どの取り方も Leibniz 則を満たす必要がある、と述べている。16 通りの規約はそれを満たす。(49) の可換な極限は、どの規約とも違うが、差が coboundary なので、閉じた格子での和と、ds = 0 での整数性は同じになる。
- **予想と結果**:当たったもの:(24)〜(26) が 16 通りの規約で成り立つこと。(49) が 16 通りのどれでもなく、線形結合でもないこと。16 通りの平均が多重線形な内挿の式であること。差が立方体の項で、閉じた格子での和が等しいこと。磁束の場で和が 2 になること。
  最初の計算の後で書いた 2 つ:(49) と `Cup` の差が、面の角度の 2 次式の立方体の項の coboundary であること。磁束の場の超立方体ごとに、SU(2) の関数の値と式が合うこと。
  外れたもの:「(49) の可換な極限は、補い合う平面の面の積(平行な 2 枚ずつの平均)だけで書ける」。書けない(48 個の重みで解がない)。dM に、向きを共有する面どうしの積がある。v0.88.0 の P₃ の形から、残りの 2 組も同じ形だと推測していた。
  M と N の形は、予想したものではなく、厳密な線形代数で見つけた。
- Wolfram Language のテスト:`Villain-Chen-abelian-instanton-number`(2⁴ の磁束 z と乱数の a、n で、ds = 0、C と Deligne 積の接続の一致、(25)、I と `VillainThetaTerm[2]` の一致、Σ I = Σ (s∪s) = −12。
  閉じた 2-cochain で、16 通りの規約の値が 8 通りであることと、平均 = `Cup` + dN(記号的な基点))。
  `NonAbelian-su2-abelian-cup-product`(磁束 (1, 1) と雑音の場の 16 個の超立方体で、W = 0、8 区間からの外挿の P と式の差が 10⁻⁴ 以内(参照実装で 1.5×10⁻⁵)。dn = 0、Σ (n∪n) = 2。式の和/2π が 2(10⁻⁹ 以内)、P の和/2π が 2(10⁻⁴ 以内)。
  原点での式、(1/2π)(f∪f)、平均の値(10⁻⁹ 単位)と、16 通りの規約の値が 8 通りであること)。新しい関数はない。Kernel の変更は、`Kernel/NonAbelian.wl` の先頭のコメントの参照実装の一覧だけ。
- 成り立つ条件と、確かめていないこと:
  - 等級:(24)〜(26) は、C の (25) とは別に、Deligne–Beilinson 積の定義から書いてあった関数(Deligne 積、θ 項)との一致(A)。強さは 5(有理数と π の厳密な計算)で、(25) の形そのものは記号的な恒等式(3。テスト `Villain-Deligne-product-curvature`)。平均 = `Cup` + dN は 3。
    (49) = (1/2π)(平均 − dM) は、v0.88.0 の閉じた形((45)〜(49) を角度で書いたもの。導出は Claude)に対しては厳密な恒等式で、形は線形代数で見つけたもの(C。導出はない)。SU(2) の関数とは、1 つの場の 16 個の超立方体で、数値で合わせた(5)。磁束の場で和が 2 であることは A(整数性)。
  - dn ≠ 0 の場(monopole)は見ていない。そこでは (25) に項が増え、内挿には定まらない所がある(v1.0.4 で、この式を、中心 Z₂ の monopole の線のある格子の、線から離れた超立方体で使った。この節の「't Hooft 線のある格子での (49) の位相」の小節)。
  - 面の角度は、最も近い整数 n で折り返したもの。da/2π が半整数に近い面(折り返しの境目)は試していない(試した場では、半整数から 0.12 以上離れている)。
  - M の、非可換な link での意味は調べていない。非可換な場での版による違い(v0.88.0)が、同じ形の立方体の項で書けるかどうかも調べていない。
  - (7) との比較は、式の形だけ。重み、|ν_c|、変数 s_h の和を入れた計算はしていない。
  - 著者には確かめていない。
  - Wolfram Language のテストは、Python に 1 行ずつ移したもの(使っている Lattice と Villain の層の関数を含む)が期待値を再現することを見ただけで、この文書を書いた時点では実行していない。

**非可換ゲージ群の Villain 化へ:Lüscher の構成との比較**(v1.0.2。新しい関数はない。`reference/su2luescher_reference.py` で確認。段階 3.2)

- **比べたもの**:Zhang–Chen は(11 ページ、付録 A)、Lüscher の幾何的な構成は、plaquette が 1 に近い場でのこの鞍点にあたる、と述べる。付録 A の (64) は、Lüscher の密度を、超立方体 h(n) の境界の 8 つの立方体の項((74) の X)の和として書いたもので、
  (72) により、2π の整数倍を除いて (49) に等しく、その整数倍はゲージの選択に依る、とある。
  Lüscher の構成は、Abe–Morikawa–Onoda–Suzuki–Tanizaki(arXiv:2303.10977。読んだのは第 2 版の 3 節、4 節、付録 A、B)が書き下した形を使った(B_p = 0、SU(2))。
  利用者(同論文の共著者)の判断(2026-12-23):比較の基準は、この形でよい。Lüscher の原論文(Commun. Math. Phys. 85 (1982) 39)は開いていない。
  使ったのは、cell c(m) の complete axial gauge の link u^m((3.5)、(3.6)。標準の線は方向 4、3、2、1 の順。同論文の脚注 2 に、この順序は Lüscher のものと違うとある)、立方体の中への内挿 S((3.17)。冪 u^y は主値で、u = −1 では定まらない)、
  P、R((3.18)〜(3.20))、遷移関数 v_{n,μ}((3.14))、格子点 n の密度 q(n)((4.2))。
  計算した量:q(n)。X^(m)(f)((74) を、c(m) のゲージの S、P、R で)。D(m) = Σ_μ [X^(m)(f(m+μ̂, μ)) − X^(m)(f(m, μ))]((64))。W + P((49))。
  体積の項は、立方体の 6 つの面の上の積分にして計算した(v0.82.0 と同じ形。2π² の整数倍を除いて決まる)。面の項は中点則。N は 1 辺の区間の数。
- **結果**(予想を先に書いた。8 つのうち 2 つが外れた。面はすべて ξ = +):
  - Abe 他が述べる性質:S の角での値 (3.15)、面の内部の点での cocycle 条件 (3.16)、v_{n,4} が定数であること、R の形 (3.20)。ずれは 1.6×10⁻¹⁵ 以下(試験用の場、角度 1.0 まで、2⁴ のすべての cell と立方体)。
    q(n) の 2 つの項は、ゲージ変換で 2.2×10⁻¹⁶ しか変わらない。
  - 一定の可換な面の角度:体積の項は 0 で、q(n)、D/2π、(W + P)/2π は (f₁₂f₃₄ − f₁₃f₂₄ + f₁₄f₂₃)/2π² に近づく(誤差は 1/N²。N = 8 で −1.5×10⁻⁶、−9.7×10⁻⁷、+3.7×10⁻⁷)。
  - **超立方体ごとに D = W + P**:試験用の場(2⁴)の 16 個の超立方体で、差の最大は、角度 0.1 までの場で 8.7×10⁻⁵、1.6×10⁻⁵、2.7×10⁻⁶(N = 4、8、16)、0.3 までの場で 5.0×10⁻³、7.0×10⁻⁴、1.7×10⁻⁴(|W + P| の最大は 0.004、0.038)。
  - **D は標準の線の順序に依らず、q(n) は依る**:順序を 1、2、3、4 にすると、D′ も W + P に近づく(0.1:6.7×10⁻⁴、1.1×10⁻⁴、2.3×10⁻⁵。0.3:9.7×10⁻³、1.6×10⁻³、3.8×10⁻⁴)。
    q(n) は、1.1×10⁻³(0.1)、1.1×10⁻²(0.3)まで変わる(N = 8。|q| の最大は 6.2×10⁻⁴、6.2×10⁻³)。cocycle 条件は、どちらの順序でも成り立つ(8.9×10⁻¹⁶)。
  - **q(n) は、D の項の組み替えではない**(外れた予想):2π q(n) = Σ_μ [X^(n−μ̂)(f(n, μ)) − X^(n)(f(n, μ))] と予想したが、差は N に依らず 1.39×10⁻³(0.1)、1.39×10⁻²(0.3)。
    v = S′⁻¹ c S を体積の項に入れると、面の上に、2 つの cell のゲージが混ざる項が残る(それを落としていた。その項まで入れた式は、確かめていない)。q(n) と D(n)/2π の差は 7.7×10⁻⁴、7.3×10⁻³ まで。
    格子全体の和は一致する(N = 8 で、q、D/2π、(W + P)/2π の和はどれも 3×10⁻⁴ 以下)。
  - 一定の磁束 (1, 1)(4⁴。面の角度 π/8):q、D/2π、(W + P)/2π は、どの点でも同じ値(10⁻¹⁷)。和は N = 2 で 1.97443、1.95546、2.01292、N = 4 で 1.99358、1.98878、2.00322、外挿で 1.99997、1.99989、1.99998。(1, −1) では符号が逆。
  - instanton(v0.84.0 の場。4⁴、中心は超立方体の中心、N = 4):ρ = 1.2 で Σq = 0.985、ΣD/2π = 1.010、Q_s = 1.014(N = 8 で 0.99627、1.00149、1.00338)。ρ = 0.7 で 0.012、0.017、0.010。
    「ρ = 1.2 で、D と W + P が 2π の整数倍だけずれる超立方体がある」という予想は外れた(どこにもない)。ただし、これらの和の体積は面の上の積分なので、2π² の整数倍は見えていない。整数の部分は、次のように別に調べた。
  - **(64) の 2π の整数倍が変わる所**:冪を取る元が −1 を通る所である。instanton の族で −1 に届くのは、中心を含む cell n のゲージでの、立方体 {n + 1̂, 1}((49) の立方体)の l(y_β, y_γ)((3.17))だけだった(探索で、ρ の 10 個ほどの値で見た)。
    中心が超立方体の中心:ρ = 0.907698、(y_β, y_γ) = (0.52744, 0.5)(1 + cos = 4×10⁻¹²)。中心が (1.7, 1.6, 1.55, 1.8):ρ = 0.827559、(0.53508, 0.72780)(2×10⁻¹¹)。
    2 つめの中心で、その立方体で S が掃く体積を、その点に向けて細かくした格子(17 × 64 × 63 点)の上の 3 次元の積分で計算すると、ρ + 0.0015 で +10.06(面からは +9.85)、ρ − 0.0015 で −9.91(面からは +9.99)。
    体積は 2π² 下がり(3 次元の積分と面からの値の差/2π² は +0.010、−1.008)、X は 2π、その超立方体の密度は 1 下がる。(49) は連続である。
  - **その大きさは、(49) の位相が π を通る大きさとは限らない**:2 つめの中心では、ρ = 0.827559 での (49) の位相は π − 0.022(8、16 区間からの外挿。16、32 からは π − 0.023)で、位相が π を通るのは 0.82495(v0.88.0)。2 つの大きさは 0.0026 違う。
    超立方体の中心では、ρ = 0.907698 での位相は π − 0.007(8、16 から)、π − 0.0006(16、32 から)で、π と区別できない(v0.85.0:π を通るのは 0.90771 と 0.90781 の間)。
- **読み方**(推論を含む。確かめたのは上の数値):
  - 冪を取る元が −1 から離れている場では、(64) を Lüscher の内挿で計算したものは (49) に等しい。同論文の付録 A の書き換え((64) から (72))と、図から読んだ線 R、T(v0.81.0)が、別の論文の式で書いた構成と合うことの確認になる。
  - (4.2) の密度 q(n) は、同じ電荷の別の配り方である(格子点 n を通る 4 つの立方体を、それぞれ両側の cell のゲージで使う。(64) は、1 つの cell の 8 つの立方体を、その cell のゲージで使う)。
  - (64) の整数の部分が変わる所は、同論文の言う「ゲージの選択の特異点」(長さ 1 の線 w の途中までを w^y とする取り方が、w = −1 で定まらない)にあたる。
    ずれた中心の instanton では、ρ が 0.82495 と 0.827559 の間で、鞍点の電荷 Q_s は 1、(64) の和は 0 のはずである(和そのものは計算していない)。
  - 超立方体の中心で 2 つの大きさが一致する理由は、分かっていない。
- Wolfram Language の関数とテストはない(利用者の決定、2026-12-23:関数は足さない)。
- 成り立つ条件と、確かめていないこと:
  - 等級:超立方体ごとの D = W + P は A(別の論文が書き下した構成との一致。ただし、(64) の形は Zhang–Chen のもの)。和の一致は A(磁束の 2、instanton の 1)。整数の部分が変わる所と、位相が π を通る所の違いは C(数値から読んだ)。強さは 5。
  - Lüscher の原論文は開いていない。「Lüscher の構成」は、Abe 他が書き下した形のことである。同論文の式は、PDF の文字の層から読んだ(cocycle 条件が成り立つことで、読み方を確かめた)。
  - 試した最も弱い場は角度 0.1 までで、Abe 他が構成の定まる条件として挙げる plaquette の範囲(ε ≲ 0.074)より、ずっと粗い。
    角度 1.0 までの場では、見た 1 つの超立方体で、D と W + P の差(2π を法として)が N = 4、8、16 で 2π の 0.150、0.044、0.013 倍で、まだ残っている。
  - 2 つの大きさの間での (4.2) の和を、立方体の中の積分で計算することはしていない(整数が 0 になることは、1 つの立方体の体積の飛びから読んだ)。−1 に届く元がほかにないことは、探索で見ただけで、参照実装にはない。
  - ξ = − の面のある場(Lüscher の構成にはない)、SU(N)、B_p ≠ 0、6⁴ 以上の格子、周期的な像を足した instanton は見ていない。文献の「instanton が格子を抜ける大きさ」の値とは比べていない。
  - 同論文の著者(Zhang、Chen)には確かめていない。

**非可換ゲージ群の Villain 化へ:|ν_c| が 0 になる速さ**(v1.0.3。新しい関数はない。`reference/su2nuc_reference.py` で確認)

- **問い**:同論文は、立方体の中への内挿が定まらない所で |ν_c| → 0 を求める((11)、(54)〜(57))。|ν_c| の形は与えていない(重みの細かい形は数値的に最適化する、とある)。
  v0.86.0 と v0.87.0 で、その一覧の 1 つの項目を除くすべての所のまわりで、立方体をはさむ 2 つの超立方体の (49) の位相が 1 回巻くことを見て、
  「|ν_c| が零点からの距離に比例して 0 になれば、|ν_c| e^{i(位相)} はなめらかでありうる」と推論した。ここでは、その推論を数値で試した。冪を変えたとき、零点のまわりで 1 次式になるのはどれか。
- **計算した量**(因子の形はここでの選択で、同論文のものではない):
  - m₋(a, b) = [(2 + min tr u_c(y))/4]^{1/2}(y は [a, b] を動く。u_c = −1 で 0、u_c = 1 で 1)、m₊(a, b) = [(2 − max tr u_c(y))/4]^{1/2}(u_c = +1 で 0)、
    d = [(1 + cos θ)/2]^{1/2}(θ は 2 つの向きの角。反対の向きで 0)。min と max は、y の等間隔の格子(80 区間)と黄金分割で求める。
  - G = (因子)^{2p} e^{i(位相)}。位相は、立方体をはさむ超立方体の (49) の値(場に合わせた格子と外挿)。零点のまわりの閉じた曲線の上で、G を曲線のパラメータについて Fourier 展開し、
    R = (±1 以外の成分の大きさ)/(±1 の成分の大きさ)とする。G が、その平面の 2 つの変数の 1 次式(単純な零点)なら、R は曲線の大きさに比例して 0 に行く。
    因子が曲線の上で一定だと、冪は R に現れない(円がそうなることがある)。それで、楕円(半径の比が 2)を使う。p = 1/4、1/2、1 を比べる(p = 1/2 が、因子そのもの)。
- **結果 1:(+, +) の立方体**(v0.86.0 の設定。4⁴ の instanton、面はすべて ξ = +、立方体 {(2, 1, 1, 1), (2, 3, 4)}、超立方体 (1, 1, 1, 1) と (2, 1, 1, 1)。動かすのは大きさ ρ と、中心の第 1 成分 c₁):
  - 中心が (c₁, 3/2, 3/2, 3/2) のとき、零点は (ρ, c₁) = (0.7551001, 2)、高さ y = 1/2。m₋/(零点からの距離)は、距離 0.005 の 8 つの向きで 2.804〜2.828(単純な零点で、ほぼ等方的)。
  - 楕円(ρ の向きに 2r、c₁ の向きに r。32 点。位相は 16 区間からの外挿)の上の R:

    | r | p = 1/4 | p = 1/2 | p = 1 |
    |---|---|---|---|
    | 0.04 | 0.233 | 0.227 | 0.285 |
    | 0.02 | 0.135 | 0.113 | 0.186 |
    | 0.01 | 0.097 | 0.056 | 0.151 |

    p = 1/2 だけが、大きさに比例して下がる。2 つの超立方体の R は 3 桁めまで同じで、巻き数は −1 と +1。16 点でも同じ値になる(r = 0.02、0.01。assert はこちら)。
    楕円を 90 度回しても(ρ の向きに r、c₁ の向きに 2r)同じ:p = 1/2 で 0.132、0.066、0.033、r = 0.01 での p = 1/4 と p = 1 は 0.087、0.143。
    中心が一般の位置 (c₁, 1.56, 1.47, 1.62) でも同じ:零点は (ρ, c₁) = (0.7423858, 2)、高さ 0.5676。p = 1/2 で 0.231、0.115、0.057、r = 0.01 での p = 1/4 と p = 1 は 0.096、0.149(2 つの超立方体の R の差は、すべての曲線で 0.0005 以下)。
    円(半径 r = 0.04、0.02、0.01、0.005)の上では、p = 1/2 の R は 0.108、0.054、0.027、0.020(最後は、位相の数値誤差の下限)で、ほかの冪もほぼ同じ値になる(r = 0.01 で 0.026、0.027、0.028)。m₋ が円の上でほぼ一定なので、冪は区別できない。
  - r = 0.01 の楕円(16 点)で m₋ e^{i(位相)} を α(ρ − ρ*) + β(c₁ − 2) に合わせると、|α| = 2.807、|β/α| = 1.006、β/α の偏角は −89.99 度と +90.01 度(2 つの超立方体)、残りは全体の 0.056。
    つまり、この平面の中で m₋ e^{i(位相)} ≈ α[(ρ − ρ*) ∓ iκ(c₁ − 2)]、κ = 1.006。
- **結果 2:ξ = − の面のある立方体**(v0.87.0 の試験用の場と立方体。2⁴、link の角度は 1.6 まで。種類は(底, 上)= (−, −)、(−, +)、(+, −)。link 1 本を exp(i v·σ) 倍にして、u_c(1/4) か u_c(3/4) を −1 か +1 にする v* のまわり):
  - 準備で分かったこと(R を計算する前に、設定を変えた):この場では、零点の近くで位相の数値積分の収束が遅い(因子が 0.007 の所で、16 区間と 32 区間の値が 0.45 まで違う)。因子/距離が向きに依る(0.18〜1.0)。
    それで、曲線は、因子が 1 次で距離になる座標(半径 0.01 の円の上の因子から決めた 2 次形式による)で描き、大きさは因子の値 m₀ で決め(楕円は (2m₀ cos t, m₀ sin t))、位相は 32 区間からの外挿を使う。
  - 位相が巻く 6 か所。超立方体 (0, 0, 0, 0)、24 点、R(p = 1/2):

    | 種類と場所 | m₀ = 0.05 | 0.025 | 0.0125 | 0.00625 | m₀ = 0.00625 での p = 1/4、p = 1 |
    |---|---|---|---|---|---|
    | (−, −) u_c(1/4) = +1 | 0.563 | 0.299 | 0.147 | 0.070 | 0.103、0.164 |
    | (−, −) u_c(3/4) = +1 | 0.138 | 0.065 | 0.031 | 0.015 | 0.083、0.139 |
    | (−, +) u_c(3/4) = −1 | 0.430 | 0.203 | 0.088 | 0.037 | 0.089、0.145 |
    | (−, +) u_c(1/4) = +1 | 1.466 | 0.644 | 0.301 | 0.145 | 0.160、0.213 |
    | (+, −) u_c(1/4) = −1 | 0.419 | 0.165 | 0.078 | 0.038 | 0.088、0.145 |
    | (+, −) u_c(3/4) = +1 | 0.072 | 0.032 | 0.014 | 0.006 | 0.081、0.139 |

    6 か所とも、曲線を小さくすれば p = 1/2 の R は大きさに比例して下がる。5 か所では、最小の曲線で p = 1/4 が 0.08〜0.10、p = 1 が 0.14〜0.16 で、下がりきらない((+, +) の場合と同じ所に落ち着く)。
    ただし、1 次式で近似できる範囲は、この場では狭い(極値を取る高さ y が大きく動く)。4 か所では、m₀ が 0.0125 以下になってから比例する。巻き数は、どの曲線でも −1。
    (−, +) の u_c(1/4) = +1 は、m₀ = 0.00625 でもまだ 3 つの冪が分かれない。m₀ = 0.003125 で、p = 1/2 が 0.070、p = 1/4 が 0.104、p = 1 が 0.159 になる(参照実装の `long` の最後の 1 行)。
  - 向きの零点 3 つ(ξ = − の面の向きを、一覧にある「反対の向き」のまわりで動かす。接平面の楕円 (2e₀, e₀)、24 点、因子は d):

    | 場合 | e₀ = 0.1 | 0.05 | 0.025 | 0.0125 | e₀ = 0.0125 での p = 1/4、p = 1 |
    |---|---|---|---|---|---|
    | (−, −):上の面の向きを、(底に運んで)底の面の向きと反対になる向きのまわりで | 0.136 | 0.105 | 0.073 | 0.047 | 0.093、0.147 |
    | (−, +):底の面の向きを、t̂ の反対のまわりで | 0.137 | 0.087 | 0.053 | 0.032 | 0.087、0.142 |
    | (+, −):上の面の向きを、(底に運んで)t̂ と反対になる向きのまわりで | 0.130 | 0.083 | 0.051 | 0.031 | 0.084、0.143 |

    R(p = 1/2) は 0 に向かうが、大きさを半分にしても 1.3〜1.7 分の 1 にしかならない(比例より遅い)。p = 1/4、1 との区別はつく。
- **結果 3:一覧にあって位相が巻かない項目**(混ざった種類で、ξ = + の面の側の半分の u_c(y) = +1。v0.87.0):因子 m₊ が一定の曲線の上で、位相そのものを Fourier 展開した。

  | 種類と場所 | 成分 1(m₀ = 0.05、0.025、0.0125) | 成分 2 | 平均の差の比 |
  |---|---|---|---|
  | (−, +) u_c(3/4) = +1(一覧にあり、巻かない) | 0.1587、0.0794、0.0399 | 0.01785、0.00438、0.00131 | 3.68 |
  | (+, +) の同じ場所(一覧にない。対照) | 0.0562、0.0281、0.0140 | 0.00100、0.00025、0.00006 | 3.92 |
  | (+, −) u_c(1/4) = +1(一覧にあり、巻かない) | 0.4619、0.2450、0.1245 | 0.05133、0.01332、0.00335 | 3.69 |
  | (+, +) の同じ場所(対照) | 0.0657、0.0328、0.0164 | 0.00447、0.00110、0.00027 | 3.89 |

  成分 1 は m₀ に、成分 2 は m₀² に比例する。「平均の差の比」は、曲線の上の位相の平均の、(0.05 と 0.025 の差)/(0.025 と 0.0125 の差)で、位相がなめらかなら 4、円錐なら 2 になる。
  一覧にない所((+, +) の同じ場所。対照)と同じ振る舞いで、位相はそこで微分できるように見える(成分 1 は対照の 3〜8 倍)。
- **読み方**(推論を含む。確かめたのは上の数値):
  - 位相が 1 回巻く零点では、種類に依らず、零点からの距離に比例する因子(m₋、m₊、d)を掛けたものが 1 次式になる。その 2 乗(p = 1)や平方根(p = 1/4)ではならない。v0.86.0 の推論は、試した 2 変数の面の中では、数値と合う。
  - 式から(計算はしていない):g がなめらかで単純な零点を持つとき、|g|^{2p−1} g がなめらかなのは、2p − 1 が 0 以上の偶数のときだけである。p = 1/2 はその最小。p = 1 は 1 回は微分できるが 2 階の微分がつながらず、p = 1/4 は微分できない。
  - 超立方体の位相は、境界の 8 つの立方体の位相の和である。ほかの 7 つがその所でなめらかなら、巻いているのは共有する立方体の位相 α_c⁽⁰⁾ で、上の G は ν_c = |ν_c| e^{iα_c⁽⁰⁾} のなめらかさを見ていることになる(ほかの 7 つは見ていない)。
  - 向きの零点では、1 次の項はあるが、その次の項がなめらかな 2 次式ではないように見える(R/e₀ が、大きさを半分にするごとにほぼ一定の量だけ増える。e₀ log(1/e₀) の形の項があれば、こうなる)。決められていない。
  - 位相が巻かない項目では、位相が微分できるので、距離に比例する因子 m₊ を掛けると |ν_c| e^{i(位相)} は円錐になり、微分できない。その 2 乗((2 − max tr u_c)/4)なら微分できる。
    だから、「一覧のすべての所で 0 で、かつ微分できる」形にするなら、項目ごとに冪が違うことになる。候補(ここでの推論で、同論文のものではない。実装していない。積そのものは、ここでは試していない。v1.0.4 で試した。この節の「|ν_c| の候補の因子の積」の小節):
    (+, +) で m₋(0, 1)。(−, −) で m₊(0, 1) d(k̂₁, k̂₂′)。(−, +) で m₊(0, 1/2) m₊(1/2, 1)² m₋(1/2, 1) d(k̂₁, t̂)。(+, −) で m₊(1/2, 1) m₊(0, 1/2)² m₋(0, 1/2) d(k̂₂′, t̂)(k̂₂′ は底に運んだ k̂₂、t̂ は u_c(1/2) の軸)。
- **予想と結果**(予想は計算の前に書いた):当たったもの:(+, +) の零点が単純であること、p = 1/2 で R が大きさに比例すること、2 つの超立方体で成分 ±1 が入れ替わること、中心が一般の位置でも、楕円を回しても同じこと、1 次式の係数(|β/α| が 1 から 3 % 以内、偏角が ∓90 度)。
  決められなかったもの:円の上での「p = 1/4、1 では比例しない」(m₋ が円の上でほぼ一定で、但し書きの場合にあたった)。
  外れたもの:ξ = − の 6 か所は、書いたとおりの大きさ(m₀ = 0.1〜0.025)では 2 か所でしか比例しなかった(小さくすると 6 か所とも)。向きの零点で「同じように比例する」は外れ(比例より遅い)。
  巻かない項目で「位相は円錐の形」という見当(確信はない、と書いていた)は外れ(微分できる)。
- Wolfram Language の関数とテストはない。|ν_c| の関数は、まだない(利用者の方針、2026-12-27:この段階は v1.0.x の更新とする。v1.1 に上げるのは、デバッグが済んで実用の段階になってから)。
- 成り立つ条件と、確かめていないこと:
  - 等級:どれも C(数値から読んだ。因子の形はここでの選択で、比べる相手の式は同論文にない)。強さは 5。
  - 試したのは、場の空間の中の 2 変数の面だけである((+, +) で 2 枚、ξ = − の各所で 1 枚)。1 つの instanton の 1 つの立方体と、1 つの試験用の場の 1 つの立方体。
  - 因子の積(上の候補)は試していない。混ざった種類で、2 つの半分がつながる高さ(u_c(1/2) = ±1。そこでは t̂ も定まらない)、極値を取る高さ y が跳ぶ所や端に着く所(因子そのものが折れる)は見ていない(v1.0.4 で、積と、u_c(1/2) = +1 の所の 1 つ、高さが跳ぶ所の 2 つを見た。この節の「|ν_c| の候補の因子の積」の小節)。
  - 超立方体 (0, 0, 0, 1) の側は、(−, −) の 1 か所で、探索のときに見ただけ(R(p = 1/2) = 0.075、0.028、0.009)。ほかの 14 個の超立方体は追っていない。
  - 位相の精度:(+, +) では、r = 0.005 より小さい曲線は試していない(位相の誤差が 10⁻⁴ ほど残る)。ξ = − の所では、m₀ ≤ 0.00625 で 16 区間は足りず、64 区間で確かめたのは探索のときの 3 本の曲線だけ(そのうち 1 本、表より小さい向きの楕円 e₀ = 0.00625 で、32 区間の値が誤っていた)。
  - ν_c の位相が軸の取り方に依ること(v0.88.0、v0.89.0)との関係は調べていない。SU(N)、6⁴ 以上の格子は見ていない。著者には確かめていない。

**非可換ゲージ群の Villain 化へ:重みと、鞍点の外の変数。link を固定したときの電荷の分布**(v1.0.3。新しい関数はない。`reference/su2weights_reference.py` で確認)

- **同論文が決めていること、いないこと**:分配関数は((4)、(16))
  Z = ∫Π_l du_l · Π_p Σ_{ξ_p}∫dk̂_p/4π · Π_c ∫dβ_c/2π · Π_h Σ_{s_h} × Π_p W₂(tr u_p, ξ_p) · Π_c W₃(2|ν_c| cos β_c) · Π_h W₄(q_h)、
  q_h = ((dβ)_h + (dα⁽⁰⁾)_h)/2π + s_h。β_c は、立方体の位相の、鞍点からのずれ。(dα⁽⁰⁾)_h は (49) の位相(`SU2SaddlePhase`)。全体の電荷は Q = Σ_h q_h = Σ_h s_h。
  求められている性質:W₂(tr u_p = −2, ξ_p = +) = 0、W₂(tr u_p = 2, ξ_p = −) = 0((14))。ξ_p の和が Wilson の重みに近いこと((15))。W₃ は正で増加((10))。W₄ は正で、|q_h| について減少((9))。|ν_c| は、内挿の定まらない所で 0((11))。
  これらのほかは、重みの形は基本的な考察からは決まらず、数値的に最適化する、とある。数値の結果は載っていない。
- **ここで選んだ形**(同論文のものではない。最適化もしていない):W₄(q) = exp(−κq²)。W₃ = exp(2λ|ν_c| cos β_c)、|ν_c| = (m₋)^{2p}(前の小節の因子。面がすべて ξ = + の立方体)。
  W₂(ξ) = (Wilson の重み) × f_ξ、f₊ = (2 + tr u_p)/4、f₋ = c(2 − tr u_p)/4(c = 1 なら f₊ + f₋ = 1 で、和は Wilson の重みに厳密に等しい)。κ = 20、λ = 20(断らない限り)。
- **計算した量**:link の場を固定し(instanton。4⁴、周期的、像なし)、補助の変数を足したときの、全体の電荷の分布 P(Q)。instanton の大きさ ρ を変える。中心の位置は 3 通りで、どれも、鞍点での電荷 Q_s が 1 つの大きさで 1 から 0 に飛ぶ(v0.85.0、v0.86.0):
  超立方体の中心(その超立方体の位相が π を通る)、立方体の中心(その loop が −1 を通る)、面の中心(その面が −1 を通る)。
- **足し方**:
  - 整数 s_h と β_c:W₃ は β_c について周期 2π なので、s_h の和は、全体の電荷 Q の和と、実数の全体での β の積分に書き直せる。
    極小(整数 s、β は 0 の近く)のまわりで W₃ を Gauss 関数に置き換えると、β を積分した重みは exp(−κ aᵀMa)。a = 位相/2π + s、M = (1 + (κ/4π²) D Λ⁻¹ Dᵀ)⁻¹、Λ = diag(λ|ν_c|)、D は立方体から超立方体への発散(1024 個と 256 個)。
    鞍点の s と、整数 1 つを ±1 変えたものを足す。M を掛けることは、共役勾配法で行う(標準ライブラリだけ)。
  - |ν_c| が 0 に近い立方体は Gauss 関数にならない。その立方体の β は、実数の上の格子で積分する(−6π から 6π、4001 点)。ほかの立方体は Gauss 近似。このときに足す整数は、その立方体をはさむ超立方体の 1 つの整数(鞍点から −2〜2)で、ほかの超立方体の整数は鞍点のままにする。
  - 面の ξ と k̂:中心の面 p0 だけ。向き k̂ は球面の格子で足す(方位角は 1/4 回転の周期を使う。20 点、引数 `long` で 104 点)。このときは、立方体の変数を鞍点(β_c = 0)に固定し、4 つの超立方体の整数だけを足す。
- **結果 0:立方体を共有する 2 つの超立方体**(格子全体ではなく、局所的な重み。λ = 1):F = ∫dβ/2π W₃(2|ν_c| cos β) V(φ + β) V(φ′ − β)、V(x) = Σ_s W₄(x/2π + s)。φ、φ′ は 2 つの超立方体の位相。
  前の小節の零点のまわりの楕円(2r と r、16 点)の上で、F の(最大 − 最小)/平均は、|ν_c| = 1 で 2.16、2.08(r = 0.02、0.01。縮まない)、p = 1/4 で 1.37、0.92、p = 1/2 で 0.81、0.41(r に比例)。
  |ν_c| が零点で 0 にならないと、β_c を積分した重みは零点で極限を持たない(近づく向きに依る)。2 つの位相は逆向きに巻き、和は巻かないので、|ν_c| → 0 なら、重みは和だけの関数になって連続になる。
- **結果 1:超立方体の中心**(Q_s は ρ = 0.9078 で飛ぶ。面はすべて ξ = +、|ν_c| = m₋):

  | ρ | Q_s | P(Q = 1):(κ, λ) = (20, 20) | (80, 20) | (20, 5) |
  |---|---|---|---|---|
  | 0.74 | 0 | 0.0012 | 0.0000 | 0.013 |
  | 0.78 | 0 | 0.0057 | 0.0000 | 0.031 |
  | 0.82 | 0 | 0.027 | 0.0000 | 0.077 |
  | 0.85 | 0 | 0.084 | 0.0009 | 0.149 |
  | 0.875 | 0 | 0.195 | 0.011 | 0.246 |
  | 0.89 | 0 | 0.302 | 0.047 | 0.321 |
  | 0.9025 | 0 | 0.411 | 0.144 | 0.391 |
  | 0.9125 | 1 | 0.503 | 0.306 | 0.448 |
  | 0.925 | 1 | 0.617 | 0.594 | 0.522 |
  | 0.94 | 1 | 0.736 | 0.857 | 0.608 |
  | 0.96 | 1 | 0.851 | 0.974 | 0.709 |
  | 0.99 | 1 | 0.941 | 0.9982 | 0.824 |
  | 1.03 | 1 | 0.983 | 0.9999 | 0.912 |
  | 1.08 | 1 | 0.9960 | 1.0000 | 0.961 |

  P(Q = 1) は ρ とともに単調に増え、0.9078 で飛ばない。重みのほとんどは、中心の超立方体の整数 1 つの変更である。0 と 1 のほかの電荷は、飛びの前後の 2 つの大きさで 1×10⁻⁵ 以下((20, 20))。
  P(Q = 1) = 1/2 になるのは、飛びの所より少し上(表から内挿して 0.912、0.921、0.921)。|ν_c| の形はほとんど効かない(どの立方体でも m₋ ≥ 0.866)。
- **結果 2:立方体の中心**(Q_s は ρ* = 0.7551 で飛ぶ。そこで立方体 {(2, 1, 1, 1), (2, 3, 4)} の loop が −1、m₋ = 0。2 つの超立方体の位相は、ρ* の下で −0.155 回転、上で +0.344 回転に近づき、差は 1/2 回転):

  | ρ | Q_s | \|ν_c\| = 1 | p = 1/4 | p = 1/2 | p = 1 |
  |---|---|---|---|---|---|
  | 0.70 | 0 | 0.00002 | 0.00001 | 0.00004 | 0.0033 |
  | 0.72 | 0 | 0.00003 | 0.00002 | 0.00017 | 0.0113 |
  | 0.735 | 0 | 0.00003 | 0.00004 | 0.0011 | 0.0220 |
  | 0.745 | 0 | 0.00003 | 0.00009 | 0.0059 | 0.0302 |
  | 0.75 | 0 | 0.00003 | 0.00019 | 0.0146 | 0.0341 |
  | 0.753 | 0 | 0.00003 | 0.00065 | 0.0253 | 0.0364 |
  | 0.757 | 1 | 0.9855 | 0.653 | 0.0517 | 0.0391 |
  | 0.76 | 1 | 0.9863 | 0.878 | 0.0865 | 0.0415 |
  | 0.765 | 1 | 0.9875 | 0.9416 | 0.189 | 0.0467 |
  | 0.775 | 1 | 0.9895 | 0.9701 | 0.545 | 0.0630 |
  | 0.79 | 1 | 0.9920 | 0.9831 | 0.880 | 0.112 |
  | 0.81 | 1 | 0.9944 | 0.9903 | 0.9669 | 0.277 |

  |ν_c| が一定(= 1)なら、P(Q = 1) は ρ* で 0.00003 から 0.986 に飛ぶ(重みが link について連続でない)。|ν_c| = (m₋)^{2p} なら飛ばず、冪が、log[P(1)/P(0)] の傾き(ρ あたり)にそのまま現れる:

  | p | 0.735〜0.745 | 0.745〜0.750 | 0.750〜0.753 | 0.753〜0.757 | 0.757〜0.760 | 0.760〜0.765 | 0.765〜0.775 |
  |---|---|---|---|---|---|---|---|
  | 1/4 | 69 | 156 | 417 | 1991 | 448 | 161 | 70 |
  | 1/2 | 168 | 183 | 186 | 186 | 184 | 180 | 164 |
  | 1 | 33 | 25 | 22 | 19 | 21 | 25 | 32 |

  p = 1/2 では ρ* を通る直線。p = 1/4 では、連続だが、傾きが ρ* で発散する。p = 1 では、傾きが ρ* で最小になる(2 階の微分がつながらない)。前の小節の「p = 1/2 で 1 次式」が、ゲージ不変な量に現れた形である。
  ρ* に内挿した P(Q = 1) は、p = 1/2 と p = 1 でほぼ同じ(0.037 と 0.038。そこでは、その立方体の W₃ が効かない)。
- **結果 3:面の中心**(Q_s は ρ₀ = 0.5580 で飛ぶ。そこで面 p0 = {(2, 2, 1, 1), (3, 4)} が −1 で、f₊ = 0。v0.86.0 の設定):

  | ρ | 第 1 の内挿だけ | 第 2 の内挿だけ | 足したもの(c = 1) | c = 0.1 | c = 0.01 | c = 0.001 | W₃ の鞍点の値を入れて、λ = 1 | m₋ の和:第 1 の内挿 | 第 2 の内挿 |
  |---|---|---|---|---|---|---|---|---|---|
  | 0.42 | 0.00000 | 0.0004 | 0.0003 | 0.0001 | 0.0000 | 0.0000 | 0.0000 | 3.840 | 0.931〜2.245 |
  | 0.50 | 0.00000 | 0.0012 | 0.0011 | 0.0008 | 0.0002 | 0.0000 | 0.0001 | 3.778 | 1.256〜2.634 |
  | 0.54 | 0.00000 | 0.0020 | 0.0020 | 0.0019 | 0.0014 | 0.0004 | 0.0002 | 3.709 | 1.417〜2.776 |
  | 0.554 | 0.00000 | 0.0024 | 0.0024 | 0.0024 | 0.0023 | 0.0019 | 0.0003 | 3.683 | 1.472〜2.817 |
  | 0.562 | 0.99995 | 0.0027 | 0.0027 | 0.0027 | 0.0032 | 0.0076 | 0.0003 | 1.598 | 1.504〜2.839 |
  | 0.58 | 0.99995 | 0.0033 | 0.0035 | 0.0050 | 0.0199 | 0.1478 | 0.0005 | 1.680 | 1.573〜2.883 |
  | 0.62 | 0.99996 | 0.0055 | 0.0074 | 0.0236 | 0.1606 | 0.6508 | 0.0012 | 1.860 | 1.722〜2.956 |
  | 0.70 | 0.99998 | 0.0160 | 0.0350 | 0.1783 | 0.6693 | 0.9526 | 0.0114 | 2.198 | 1.989〜3.013 |

  第 1 の内挿だけなら、P(Q = 1) は ρ₀ で 0 から 1 に飛ぶ。p0 の ξ と k̂ を足すと飛ばない。これは c に依らない。
  値は、同論文が決めていない選択に強く依る。c = 1 では、この instanton は ρ = 0.70 でも電荷 0 がほとんどで、c = 0.001 なら ρ₀ の上で電荷 1 に戻る。
  第 2 の内挿で電荷が 1 になる向きは、−t̂ のまわりの帽子(探索のときに見た範囲で、球面の 5〜21 %)だが、そこでは電荷が 4 つの超立方体に分かれ、W₄ で重みが下がる。
  立方体の因子:p0 を含む 4 つの立方体の m₋ の和は、第 1 の内挿では ρ₀ で連続でない(3.68 から 1.60 に下がる。f₊ = 0 の所なので、重みは連続のまま)。
  ρ₀ では、第 1 の内挿と第 2 の内挿(k̂ = ±t̂)は SU(2) の中の同じ道を通るが、高さ y への依り方が違うので、立方体の loop が違う。
  W₃ の鞍点での値 exp(2λ Σ m₋) を掛けると(c = 1)、どちらの内挿の重みが大きいかに立方体の因子が効き、P(Q = 1) は λ = 1 で 0.012 以下(表の右から 3 つめの列)、λ = 5 で 0.00005 未満になる。(v1.0.14 の断り:この表の値は、どれも、立方体の角度を鞍点に置き、p0 を含む 4 つの超立方体の整数だけを足したもの。角度を積分して、ほかの整数も足すと、ρ = 0.59、λ = 5 で 3.18×10⁻³ になる:小節「作用が 6/11 より下の場での、重みと電荷」の結果 3)(v1.0.15 の断り:λ = 1 では、その和は計算していない。整数を 1 つまで変える和も使えない:何もない場でも、整数 1 つの重みの 256 倍が、κ = 20、λ = 1 の Gauss 近似で 3.17 で、1 を超える。Code の指摘)
- **読み方**(確かめたのは上の数値だけ):
  - 鞍点の値(なめらかな場では Lüscher の構成と同じ。v1.0.2)が 1 から 0 に飛ぶ 3 種類の所を、補助の変数を足した分布は連続に通る。それぞれ、同論文の条件のうち、s_h が力学変数であること、|ν_c| → 0((11))、W₂(+) → 0((14))が効いている。
    同論文の「u_p はどの群の元でもよい」(3 節の冒頭。幾何的な構成では、plaquette が 1 に近くない配位は除かれる)の中身を、1 つの族の 3 つの位置で数値にしたことになる。ただし、重みの形はここでの選択である。
  - 連続性のほかは、同論文が決めていない選択で決まる:κ と λ、第 2 の内挿の重みの大きさ c、|ν_c| の形(立方体の因子を通して、どちらの内挿の重みが大きいかも決める)。
  - 式から(計算はしていない):u_p = −1 のまわりでは、第 1 の内挿は −1 に近づく向きに依るので、f₊ のどの冪でも、重みはなめらかにはならない(|ν_c| の零点とは違う)。
- **予想と結果**(予想は計算の前に書いた):当たったもの:|ν_c| が一定なら局所的な重みの幅が縮まないこと。3 つの族で、補助の変数を足せば飛ばないこと(第 1 の内挿だけ、|ν_c| = 1 では飛ぶこと)。p = 1/2 で log[P(1)/P(0)] が直線になること。Gauss 近似の補正が小さいこと。
  外れたもの:超立方体の族で「P = 1/2 になる ρ は飛びの所より下」(上だった。推論の符号が逆)、「ρ = 0.98 で 0.95 より上」(0.99 で 0.941)、「κ = 80 で、移る幅が 3〜5 分の 1」(2.6 分の 1)。
  立方体の族で「1/2 になるのは ρ* から 0.005 以内」(0.019 上)、「p = 1 の傾きは、隣で半分以下」(19 と 25。W₄ から来る傾きを忘れていた)。
  面の族で「ρ₀ での P(Q = 1) は 0.03〜0.3」(0.0025)、「ρ = 0.70 で 0.9 より上」(0.035。c = 0.001 なら 0.95)。
- Wolfram Language の関数とテストはない。重みの関数は、まだない(利用者の方針、2026-12-27:この段階は v1.0.x の更新とする。v1.1 に上げるのは、デバッグが済んで実用の段階になってから)。
- 成り立つ条件と、確かめていないこと:
  - 等級:どれも C(重みの形はここでの選択で、比べる相手の数値は同論文にない)。強さは 5。
  - Gauss 近似:正確な W₃ との差は、探索のときに、Gauss 分布から β を取って重みを付け直して見積もった(log[P(他方)/P(鞍点)] の変化が、λ = 20 で 0.01 以下、λ = 5 で 0.04 以下。超立方体の族の 3 つの大きさ)。
    この確かめは NumPy を使ったので、参照実装にはない。整数 2 つ以上の変更は、参照実装では足していない(探索のときは 2 つまで足した。参照実装の値との差は、0.001 以下)。
  - 位相の精度:遠くの超立方体の位相は等間隔の 8 区間(位相が 0.1 より大きい所は 16 区間からの外挿)。256 個の和は、整数から 0.0012 回転以内(超立方体の族の 2 つの大きさ)。立方体の族の ρ* のすぐ隣(0.753、0.757)では、16 区間と 32 区間で 0.009、0.005 回転違う(64 区間では確かめていない)。
  - 面の族では、立方体の変数を鞍点に固定した(結果 1、2 の積分は入れていない)。足した ξ は p0 だけ。向きの格子が粗い所がある(立方体の loop の零点に近い向きでは、位相の和が整数から 0.15 回転までずれる。球面の 3 % 以下)。
  - (κ, λ) は 3 組((20, 20)、(80, 20)、(20, 5))で、立方体と面の族は 1 組。W₃、W₄ のほかの形は試していない。ξ = − の面のある立方体の |ν_c|(前の小節の候補。v1.0.4 で、次の小節で試した)は使っていない。
  - 1 つの instanton(4⁴、像なし)の 3 つの位置だけである。配位の生成(Monte Carlo)はしていない。6⁴ 以上、SU(N) は見ていない。著者には確かめていない。

**非可換ゲージ群の Villain 化へ:|ν_c| の候補の因子の積、混ざった種類のつなぎ目、折れ**(v1.0.4。新しい関数はない。`reference/su2nucproduct_reference.py` で確認)

- **問い**:v1.0.3 の小節(|ν_c| が 0 になる速さ)は、内挿の定まらない所の一覧((54)〜(57))のうち、位相が巻く所では距離に比例する因子、巻かない所ではその 2 乗、という読み方から、種類ごとの因子の積の候補を書いた。積そのものは試していなかった。ここでは、その積を数値で試した。
  候補(ここでの推論で、同論文のものではない。パッケージの関数でもない):(+, +) で m₋(0, 1)。(−, −) で m₊(0, 1) d(k̂₁, k̂₂′)。(−, +) で m₊(0, 1/2) m₊(1/2, 1)² m₋(1/2, 1) d(k̂₁, t̂)。(+, −) で m₊(1/2, 1) m₊(0, 1/2)² m₋(0, 1/2) d(k̂₂′, t̂)
  (m₋(a, b)、m₊(a, b) は高さ y が [a, b] を動くときの v1.0.3 の因子、d(x, y) = [(1 + x·y)/2]^{1/2}、k̂₂′ は底に運んだ k̂₂、t̂ は u_c(1/2) の軸)。
- **計算した量**:場、立方体、種類、場所は v0.87.0 のもの(2⁴ の試験用の場。link 1 本を exp(i v·σ) 倍にする)。曲線は v1.0.3 と同じ作り方:その場所で 0 になる因子(下では「単独の因子」)が距離になる座標の楕円 (2m₀ cos t, m₀ sin t)、24 点、位相は 32 区間からの外挿、超立方体 (0, 0, 0, 0)。
  G = (積) e^{i(位相)}。位相が巻く所では R = (±1 以外の成分の大きさ)/(±1 の成分の大きさ)。巻かない所では、単独の因子が一定の曲線の上で、成分 0 と、R0 = (0 以外の成分の大きさ)/(成分 0 の大きさ)。
- **結果 1:位相が巻く 8 か所**(R は「単独の因子、積」の順):

  | 種類と場所 | m₀ = 0.0125 | 0.00625 | ほかの因子の積(m₀ = 0.00625 の曲線の上) |
  |---|---|---|---|
  | (+, +) u_c(1/4) = −1 | 0.0676、0.0676 | 0.0334、0.0334 | 1 |
  | (+, +) u_c(3/4) = −1 | 0.0454、0.0454 | 0.0210、0.0210 | 1 |
  | (−, −) u_c(1/4) = +1 | 0.1472、0.1472 | 0.0704、0.0704 | 0.7480(一定) |
  | (−, −) u_c(3/4) = +1 | 0.0310、0.0310 | 0.0148、0.0148 | 0.7480(一定) |
  | (−, +) u_c(3/4) = −1 | 0.0882、0.0885 | 0.0366、0.0368 | 0.3945〜0.4000 |
  | (−, +) u_c(1/4) = +1 | 0.3007、0.4245 | 0.1447、0.2130 | 0.0153〜0.0227 |
  | (+, −) u_c(1/4) = −1 | 0.0784、0.0788 | 0.0383、0.0385 | 0.2449〜0.2469 |
  | (+, −) u_c(3/4) = +1 | 0.0137、0.0329 | 0.0062、0.0162 | 0.1017〜0.1056 |

  - 8 か所とも、積の R は大きさに比例して下がる(半分にして 1.99〜2.40 分の 1)。巻き数は、どの曲線でも −1。
    6 か所では、積の R は単独の因子の R と 0.5 % 以内で同じである((+, +) では積が単独の因子そのもので、(−, −) では d が定数)。
  - 2 か所((−, +) の u_c(1/4) = +1 と、(+, −) の u_c(3/4) = +1)では、積の R が単独の因子の 1.5 倍と 2.6 倍になる。そこではほかの因子が小さく(0.02 と 0.10)、曲線の上でなめらかに変わる。
    その変わる幅は曲線と一緒に半分になる((−, +) の所で、0.0128〜0.0278、0.0153〜0.0227、m₀ = 0.003125 で 0.0168〜0.0205)ので、積が 1 次の零点を持つことは変わらない。m₀ = 0.003125 での R は 0.0695、0.1051。
    極値の高さの跳び(下の結果 4)のせいではない(探索のときに、各点の因子と高さを見た。その曲線の上で跳ぶのは m₋(0, 1/2) の高さで、(−, +) の積には入らない。参照実装は、ほかの因子の積の範囲だけを出す)。
- **結果 2:一覧にあって位相が巻かない 2 か所**(単独の因子 m₊ が一定で m₀ に等しい曲線、24 点。m₀ = 0.05、0.025、0.0125):

  | 種類と場所 | 2 乗:成分 0/m₀² | 2 乗:R0 | 2 乗なし:成分 0/m₀ | 2 乗なし:R0 |
  |---|---|---|---|---|
  | (−, +) u_c(3/4) = +1 | 0.09654、0.09655、0.09656 | 0.1733、0.0868、0.0435 | 0.09658、0.09656、0.09656 | 0.1714、0.0859、0.0430 |
  | (+, −) u_c(1/4) = +1 | 0.08788、0.07999、0.07824 | 0.4602、0.2423、0.1228 | 0.08320、0.07888、0.07798 | 0.3928、0.2033、0.1026 |

  候補のとおりに 2 乗で入れると、成分 0 は m₀² に比例し、R0 は大きさに比例して下がる(2 次の零点で、試した精度では微分できる)。2 乗しないと、成分 0 が m₀ に比例する(円錐)。
- **結果 3:混ざった種類のつなぎ目**(種類 (−, +)。底の link を動かし、u_c(1/4) = +1 の所から u_c(y) = +1 の曲線を高さ 1/2 までたどると、v = (−0.26284, 0.36918, 2.02023) で u_c(1/2) = +1 になる。そこでは、内挿の 2 つの半分がつながり、t̂ が定まらない):
  - そこで、積の 0 の集合が 3 つ会う:u_c(y) = +1 の曲線の y < 1/2 の側(位相が巻く)、同じ曲線の y > 1/2 の側(巻かない)、t̂ が k̂₁ と反対になる半直線(巻く)。
    巻き数(2 つの超立方体。半径 0.02 と 0.01 の円、12 点、16 区間):y = 0.45 の点のまわりで −1 と +1、y = 0.55 の点のまわりで 0 と 0、半直線の上の点(u_c(1/2) の角度が 0.1)のまわりで −1 と +1。種類 (+, +) では、同じ円のどれでも 0。
    巻きは、曲線から半直線に移る。候補は、巻く 2 つに 1 乗、巻かない 1 つに 2 乗の因子を当てているので、巻き数と合っている。
  - 半直線の上(つなぎ目から 0.36):d が 0.0196〜0.0419、0.0099〜0.0204、0.0050〜0.0101 の楕円で、d だけの R は 0.0689、0.0359、0.0195、積の R は 0.1073、0.0547、0.0285(半分にして 1.96、1.92 分の 1)。
  - y = 0.45 の曲線(つなぎ目から 0.14。m₀ = 0.0125、0.00625、0.003125):単独の因子の R は 1.2508、0.4368、0.1798、積の R は 1.1092、0.9139、0.6011。積は、この大きさではまだ 1 次式になっていない。
    ほかの因子の積が、最小の曲線の上で 0.0003〜0.0018 と 6 倍変わる。つなぎ目で 0 になる m₊(1/2, 1) が、積に 2 乗で入っているためである(探索のときに見ると、m₊(1/2, 1) はその曲線の上で 0.028〜0.060)。
  - y = 0.55 の曲線(巻かない。m₊ = 0.02、0.01、0.005):2 乗の因子で、成分 0/m₀² は 0.04033、0.03717、0.03667、R0 は 0.4987、0.2924、0.1500。
- **結果 4:折れ**(零点から離れた所。v = 0 から零点までの線分を 400 等分し、6 つの因子の、極値を取る高さ y が 0.1 より大きく跳ぶ所を探した):
  - u_c(1/4) = −1 の所への線分(底の link):m₊(0, 1/2) の高さが、線分の 0.771 の所で 1/2 から 0 に跳ぶ(因子の値は 0.854)。線分に沿った傾きは 0.124 から 0.069 に変わる。
  - u_c(3/4) = +1 の所への線分(上の link):m₋(1/2, 1) の高さが、0.876 の所で 1/2 から 1 に跳ぶ(値は 0.879)。傾きは 0.119 から −0.164 に変わる。
  - どちらの線分でも、m₋(1/2, 1) と m₊(0, 1/2) の極値は、401 点すべてで、高さの範囲の端にある。
- **u_c(0.55) = −1 の所**(上の link。u_c(3/4) = −1 の所からたどった):(+, +) と (−, +) は、半径 0.01、0.004、0.0015 の円で 1 回巻く。(+, −) は、0.01 で 1 回巻き、0.004 と 0.0015 では巻かない。
  v0.87.0 の表((+, −) では、u_c = −1 は高さ [1/2, 1] では一覧にない)と、そこでの注意(近くに、一覧の別の項目「k̂₂′ が t̂ と反対」がある)に合う。
  u_c(1/2) = −1 になる所(もう 1 つのつなぎ目)は、見つけられなかった(上の link での Newton 法が、高さ 0.55 から 1/2 へ収束しない)。
- **読み方**(推論を含む。確かめたのは上の数値):
  - 候補の積は、試した一覧の所では、ねらいどおりに振る舞う:位相が巻く所で 1 次の零点、巻かない所で 2 次の零点。
  - ほかの因子が小さい所では、積が 1 次式で近似できる範囲は、単独の因子より狭い。つなぎ目に近づくと、その範囲は縮む。つなぎ目そのものでの振る舞いは、見ていない。
  - 積は連続だが、極値の高さが跳ぶ所で微分できない。関数にするなら、min と max をなめらかなものに替えるかどうかを決める必要がある(試していない)。
- **予想と結果**(予想は計算の前に書いた):当たったもの:8 か所での下がり方、巻かない 2 か所での成分 0 と R0、つなぎ目のまわりの 3 つの巻き数、半直線の上での下がり方、折れがあること。
  外れたもの:「積の R は、最小の曲線で単独の因子の R の 20 % 以内」(8 か所のうち 6 か所。ほかの因子が小さい 2 か所では 1.5 倍と 2.6 倍)。
  「つなぎ目の近くの曲線でも、積の R は半分にして 1.4〜2.6 分の 1、単独の因子の 1〜3 倍」(確信はない、と書いていた。y = 0.45 の曲線では 1.2、1.5 分の 1 で、3.3 倍)。
  探索のときのスクリプトは、u_c(1/2) = −1 の所を求める Newton 法が収束していないことを確かめていなかった(あとで残差を見て分かった)。参照実装は、根をたどる 1 歩ごとに残差を確かめる。
- Wolfram Language の関数とテストはない。|ν_c| の関数は、まだない。
- 成り立つ条件と、確かめていないこと:
  - 等級:どれも C(数値から読んだ。積の形はここでの推論で、比べる相手の式は同論文にない)。強さは 5。
  - 1 つの試験用の場の 1 つの立方体で、場の空間の中の 2 変数の面だけである。積を見たのは超立方体 (0, 0, 0, 0) だけ(巻き数は 2 つの超立方体)。
  - 位相は 32 区間からの外挿で、64 区間とは比べていない(v1.0.3 の探索では、最小の曲線 1 本で 32 区間の値が誤っていた)。単独の因子の R は、v1.0.3 の値と同じである。
  - (+, −) のつなぎ目、u_c(1/2) = −1 のつなぎ目、つなぎ目そのもの、もっと小さい曲線は見ていない。向きの零点 3 つは計算していない(link を固定すると、ほかの因子は定数なので、R は v1.0.3 の値と同じ)。
  - 折れは 2 本の線分で見ただけである。折れが重み(前の小節の P(Q))に与える大きさ、min と max のなめらかな代わりは、試していない。
  - SU(N)、ほかの場は見ていない。著者には確かめていない。

**非可換ゲージ群の Villain 化へ:'t Hooft 線のある格子での (49) の位相。可換な link の場合の cup 積の式**(v1.0.4。新しい関数はない。`reference/su2thooft_reference.py` で確認)

- **設定**(ここでの選択。同論文には、この背景場はない):B を、plaquette の上の 0 と 1 の値の cochain とする(中心 Z₂ の 2-cochain)。dB が奇数の立方体は Z₂ monopole(この節の `CenterMonopoles` と同じ意味)で、その並びが 't Hooft 線。線の立方体の上で q = dB とする。
  8 つの立方体のすべてで dB が偶数の超立方体を、ここでは「平坦」と呼ぶ。平坦な超立方体では、32 本の link の上の符号 λ で B = dλ(mod 2)と書ける。link を (−1)^λ 倍して、(49) の位相をこれまでどおりに計算する(λ の取り方の違いは、符号によるゲージ変換)。
  F を、平坦な超立方体の位相の和(mod 2π)とする。重み e^{iθF/2π} は、線の外での θ 項にあたる。平坦でない超立方体(ここでは、線の立方体を含む 8 個)には、この設定では位相がない。
- **式**(ここで、数値の前に手で導いた。同論文にはない):link が exp(i a σ₃) のとき、(−1)^λ 倍した link の面の角度は f = da + πB である(|f| < π の間は、折り返しが要らない)。
  v0.89.0 の式から、平坦な超立方体 h の位相は Φ_h(f) = (1/2π)[16 通りの規約 ε での (f ∪_ε f)_h の平均 − (dM)_h]。周期的な格子では、dM の和は 0。規約ごとに Leibniz の規則を使うと

  (1/2π) Σ_{すべての h} (f ∪_ε f)_h = (1/2) Σ (a ∪_ε dB − dB ∪_ε a) + (π/2) Σ (B ∪_ε B)。

  a ∪ dB と dB ∪ a は、線の立方体の、向かい合う 2 つの角から出る、立方体に直交する向きの link の a である。第 4 の向きにまっすぐな線では、足し上げると、その角を通る holonomy H = Σ_{x₄} a₄ になり、
  右辺の第 1 項は −Σ_線 q (H(角) + H(反対の角))/2 である。16 通りの平均は、立方体の 8 つの角の平均になる。だから

  F = W − Σ_{平坦でない h} Φ_h(f)、 W = −Σ_線 q ⟨H⟩ + (π/2) ⟨Σ (B ∪ B)⟩

  (⟨ ⟩ は、8 つの角、16 通りの規約の平均)。F の式の第 2 項は、平坦でない超立方体の面の角度だけに依る。
- **場**:4⁴。B は、x₁ = 1 と x₁ = 2、(x₂, x₃) = (1, 1)、すべての x₄ の (2, 3) の面で 1。dB は、(1, 2, 3) の立方体の (0, 1, 1, t) で +1(線 1)、(2, 1, 1, t) で −1(線 2)。256 個の超立方体のうち 8 個が平坦でない。
  a は、Σ (da + πB)² を最小にするもの(共役勾配法。最小値は 17.765288 で、a₄ = 0。線 1 の立方体の 6 つの面の f は −0.5105、0.7069、±0.4811 で、外向きの和は π)に、雑音 0.15 sin(1.3x₁ + 2.1x₂ + 0.7x₃ + 1.9x₄ + 0.9μ) を足したもの。
  最大の |f| は 0.9487。この B では、どの規約でも B ∪_ε B = 0。
- **結果**:
  1. 248 個の平坦な超立方体で、SU(2) の内挿から計算した位相(場に合わせた格子と外挿。8 区間)と Φ_h(f) の差は、最大 5.9×10⁻⁸(差の大きい 24 個を 16 区間で計算すると 3.7×10⁻⁹)。
  2. 恒等式:Φ_h(f) の平坦な超立方体の上の和は −0.084004529 で、W − (ほかの 8 個の和) = −0.080861822 − 0.003142707 に等しい。W は、Leibniz の規則での値と、holonomy の平均としての値が一致する。
  3. 16 通りの規約:(1/2π) Σ_{すべての h} (f ∪_ε f) は 4 つの値(−0.217044、−0.159008、−0.047594、0.100198)を取り、どれも、上の「2 つの角の holonomy」の式に 10⁻¹⁶ で等しい。平均は W。
     規約で変わるのは、Wilson 線が線の立方体のどの角を通るかだけで、その電荷は変わらない。
  4. 台地の上の holonomy(x₁ = 0, 1 で a₄ に φ₁/4、x₁ = 2, 3 で φ₂/4 を足す):F は −(φ₁ − φ₂) だけ変わる。式では厳密に(平坦でない 8 個の項は変わらない)、SU(2) の内挿からの位相では 6 桁まで((φ₁, φ₂) = (0.6, 0)、(1, 0)、(0.4, −0.4) で −0.600000、−1.000000、−0.800000)。
  5. 可換でない link(線 1 の立方体の 8 つの角を通る 8 本の列の、第 4 の向きの link を exp(i(φ/4) n·σ) 倍にする。n = (sin γ, 0, cos γ))。F の変化:

     | γ | φ = 0.2 | 0.4 | 0.8 |
     |---|---|---|---|
     | 0 | −0.200000 | −0.400000 | −0.800000 |
     | π/3 | −0.100018 | −0.200596 | −0.404730 |
     | π/2 | −0.000063 | −0.000255 | −0.000996 |
     | 2π/3 | +0.100002 | +0.200321 | +0.403263 |

     φ = 0.8 まで、−φ cos γ から 0.005 以内。γ = π/2 では φ について偶(φ = −0.4 と 0.4 で、どちらも −0.000242。16 区間)で、φ² に比例する(−0.0016 φ² ほど)。
  6. SU(2) の雑音(角度 0.3 まで)をすべての link に足した場で、link 1 本を角度 0.5 の回転倍にする。線から遠い link では、F の変化は 8 区間で 3.3×10⁻⁵、16 区間で 2×10⁻⁶。線 1 の立方体の link では 0.002224 と 0.002251。
- **読み方**(推論を含む):
  - 重み e^{iθF/2π} のもとで、q の線は、link の U(1) の電荷 −qθ/2π を持つ(Witten 効果の形)。θ = 2π で 1 単位。
    U(1) の Villain の層の同じ事実(この節の「θ 項のもとでの 't Hooft 演算子:Witten 効果」。cup 積 1 つでは、電荷は 2 つの写しに半分ずつ乗る)と同じ形で、(49) は 16 通りの規約の平均なので、ここでは 8 つの角に等しく乗る。
  - 可換な link では、平坦でない超立方体にも同じ式 Φ_h(f) を使うと、すべての超立方体の上の局所的な式 (1/2π) Σ Φ_h(f) = W/2π ができる。これは候補の 1 つで、線の超立方体だけに依る項を足す自由は残る。
  - 結果 5 は、「電荷は、holonomy の、線のまわりの磁束の向き(ここでは σ₃)の成分に結合している」と読める。試した回し方は 1 つだけである。
  - 結果 6 は、「F は、線の所の link だけに依る」と読める。試した link は 2 本だけである。
- **予想と結果**(予想は計算の前に書いた):6 つのうち 5 つが当たり(結果 1〜5 と、規約ごとの式)。結果 6 のうち、「線の立方体の link を変えると、F は 0.01 より大きく変わる」は外れ(0.0022)。
- Wolfram Language の関数とテストはない。
- 成り立つ条件と、確かめていないこと:
  - 等級:式は、v0.89.0 の式(線形代数で見つけたもの。C)と Leibniz の規則から導いたもので、1 つの場で数値で確かめた(強さ 5)。設定(B、平坦な超立方体、F)はここでの選択で、比べる相手は同論文にない(C)。
  - 可換な link に限る(結果 5、6 を除く)。1 つの格子、まっすぐな線 2 本の B が 1 つ、場が 1 つ。|f| は 0.95 まで(折り返しは使っていない。a を 2π の整数倍だけ変えて折り返しを直したときに式が変わらないことは、手で確かめただけ)。
  - **可換でない link では、平坦でない超立方体の項を定義していない。**θ 項と 't Hooft 線を一般の配位で同時に入れる構成にはなっていない(v1.0.6 で、平坦でない超立方体も含む和の候補を 1 つ作って試した。この節の「可換でない link での 't Hooft 線」の小節)。
  - 線の framing(統計)は見ていない。この B では、framing が入りうる項 B ∪ B と B ∪₁ dB がどちらも 0 で(参照実装で確かめている)、線自身が作る a₄ も 0 である。曲がった線、交わる線、B ∪ B ≠ 0 の B は試していない(v1.0.5 で、曲がった線と B ∪ B ≠ 0 の B を見た。この節の「ほかの形の 't Hooft 線」の小節)。
  - SU(N)、ほかの格子は見ていない。著者には確かめていない。

**非可換ゲージ群の Villain 化へ:ほかの形の 't Hooft 線。可換な link で、線自身の場が (49) の位相に残すもの**(v1.0.5。新しい関数はない。`reference/su2thooftloops_reference.py` で確認)

- **設定**(「't Hooft 線のある格子での (49) の位相」の小節と同じ。ここでの選択):B は plaquette の上の整数の cochain で、dB が奇数の立方体の閉じた並びが 't Hooft 線の輪。F は、平坦な超立方体の (49) の位相の和。
  ここでは、B を双対格子の歩数の閉じた列から作る:列を空の列まで縮める間に掃く双対 plaquette が面で、それが横切る plaquette の上で B = ±1 とする(符号は、dB が輪の立方体の上で ±1、ほかで 0 になるように決める)。
  link は exp(i a σ₃) で、a は Σ f² の最小(f = da + πB)。これを「線自身の場」と呼ぶ。格子は 4⁴(1 つだけ 6⁴)。
  配位は 26 個:平面の 2 × 2 の長方形、ねじれた八角形 1 2 3 4 −1 −2 −3 −4(どの鏡映でも自分に重ならない)とその像 5 つ(方向 1 の鏡映、方向 4 の鏡映、方向 1 と 2 の入れ替え、回転 (1 2)(3 4)、回転 (1 2 3))、
  対称性の少ない輪 A、B、C と、B と C の像 5 つずつ、2 倍の大きさの八角形(6⁴)、閉じた面と帯((1, 2) plaquette の x₁ = x₂ = 1 の閉じた面と、(3, 4) plaquette の x₃ = x₄ = 1、x₁ ∈ S の帯。|S| = 0〜4)。
- **記号**:W_ε = (1/2π) Σ_全部 f ∪_ε f(ε は cup 積の 16 通りの規約)。hol_ε = (1/2) Σ (a ∪_ε dB − dB ∪_ε a)。n は、B の、6 つの面ごとの格子全体の和で、Pf = n₁₂n₃₄ − n₁₃n₂₄ + n₁₄n₂₃。
  Cnf、Mnf は、平坦でない超立方体(線の超立方体)の上での、16 通りの平均の cup 積の和と、dM の和(どちらも 1/2π 倍)。F = (W_ε の平均)− Cnf + Mnf。
- **結果**(1〜3 は、26 配位と 16 規約のすべてで、丸めの範囲で成り立つ):
  1. W_ε = hol_ε + (π/2) Σ B ∪_ε B(Leibniz の規則)。hol_ε は、輪を −ε/2 と +ε/2 だけ平行移動した 2 本の上の a の holonomy の和の半分である(輪の向きは (−1)^{μ−1} dB)。
     規約ごとに、Witten 効果の Wilson 線は、超立方体の対角線の半分だけずらした 2 本の輪に、電荷を半分ずつ載せる。この式は、数値の前に導いた。
  2. **W_ε = π Pf/L⁴ が、どの規約でも成り立つ。**線自身の場は、輪の形にも規約にも依る項を作らない。残るのは f の定数の部分で、体積で消える(八角形で π/256、2 倍の八角形で 16π/1296、長方形と輪 A で 0)。
     理由(数値のあとで導いた):Σ f ∪_ε g は、f と「g の双対を ε/2 だけ平行移動したもの」の内積である。最小の場は π(co-exact な cochain + 定数)で、co-exact の双対は双対格子で exact であり、co-exact と exact は直交する。
     乱数の 3-cochain ω から作った f₀ = d†ω で、Σ f₀ ∪_ε f₀ が 16 規約とも 0(10⁻¹⁰)になることを、参照実装で確かめている。
     八角形では、Σ B ∪_ε B は ε = ++++ と −−−− で 1、ほかの 14 規約で 0 で、hol_ε は π/256 − π/2 と π/256 である。ずらした 2 本の上の holonomy と Dirac の面の項が打ち消しあう。
  3. a に滑らかな α を足すと、W_ε = π Pf/L⁴ +(ずらした 2 本の上の α の holonomy の和の半分)。16 規約は 8 つの値を取る(八角形で −0.531824 〜 +0.561878、平均 −0.107888)。
     規約の違いは、Witten 効果の電荷を載せる場所の違い(対角線の半分)で、輪の自分自身との項ではない。
  4. 線の超立方体を除いた和 F には、輪の形に依る値が残る(線自身の場):

     | 輪(双対格子の歩数) | Pf | Cnf | Mnf | F |
     |---|---|---|---|---|
     | 長方形(1 1 4 4 −1 −1 −4 −4) | 0 | 0 | 0 | 0 |
     | 八角形(1 2 3 4 −1 −2 −3 −4) | 1 | 0.056527 | 0 | −0.044255 |
     | 輪 A(1 2 3 −1 4 −2 −3 −4) | 0 | 0 | 0 | 0 |
     | 輪 B(1 1 2 3 3 4 −1 −2 −1 −3 −4 −3) | 1 | 0.009660 | 0.022194 | 0.024806 |
     | 輪 C(1 2 −1 3 4 −2 −3 −4) | 1 | 0.051208 | −0.006302 | −0.045239 |
     | 2 倍の大きさの八角形(6⁴) | 16 | 0.029154 | 0 | 0.009631 |

  5. 方向 1、方向 4 の鏡映では、Cnf と Mnf は符号を変える。方向 1 と 2 の入れ替えで Cnf は符号を変え、2 つの回転で Cnf は変わらない。**Mnf は、そのどちらでもない**:輪 C では、入れ替えのあと +0.005615、2 つの回転のあと −0.005615、−0.025511(輪 B では +0.022245、+0.020220、+0.002347。八角形では、どの像でも 0)。
     (49) の値が軸の順序と向きの取り方に依ること(v0.88.0)が、和に現れたものである。SU(2) の関数(8 区間)でも、輪 C のまわりの平坦な 248 個の超立方体の位相の和は −0.045239、同じ輪を回転 (1 2 3) で置き直すと −0.064448 になる(式との差は 2×10⁻⁸ 以下)。
  6. 閉じた面と帯:W_ε = π|S|/4(どの規約でも)。F = 0、0.608684、1.521709(= π/2 − π/64)、2.434734、π(|S| = 0〜4)。F(1) + F(3) = π − π/32。|S| = 4 は、閉じた 2 枚の面の分数の電荷 1/2 にあたる。Σ B ∪_ε B は 0、1、2、2、2 で、規約に依らない。
- **読み方**(ここでの推論):
  - 可換な link では、θ の項に、線自身の場による framing への依存はない。16 通りの規約は Wilson 線を載せる場所の違いで、線自身の場については Dirac の面の項と打ち消しあい、外の場の holonomy にだけ違いが出る。
  - Cnf と Mnf は、この設定で位相を持たない超立方体の上の和で、そこに何を置くかの自由度と同じものである。可換なら、そこにも Φ_h を使えば、全部の和は π Pf/L⁴ だけになる(「't Hooft 線のある格子での (49) の位相」の小節の候補)。
    Mnf が軸の取り方に依るので、可換でない link で線の超立方体の項を決めるときには、dM にあたる部分の扱いを決める必要がある(v1.0.6 で、取り方について平均する形を試した。この節の「可換でない link での 't Hooft 線」の小節)。
- **予想と結果**(予想は計算の前に書いた):当たりは、結果 1、長方形ですべてが 0 になること、鏡映・入れ替え・回転での Cnf の振る舞い、結果 6 の値、SU(2) の関数との一致。
  外れは 3 つ:長方形の規約ごとの値の大きさ(実際はすべて 0)、八角形の W_ε が規約に依ること(実際はすべて π/256)、帯の Σ B ∪_ε B が規約に依ること(実際は依らない)。
  結果 2 は予想になかった。Mnf の軸への依存は、八角形では見えず(Mnf = 0)、最初の計算のあとに足した輪 B、C で見えた。
- Wolfram Language の関数とテストはない。
- 成り立つ条件と、確かめていないこと:
  - 等級:結果 1〜3 は、Leibniz の規則と、格子の上の co-exact と exact の直交から導ける式で、26 配位で数値で確かめた(強さ 5)。結果 4〜6 は数値(強さ 5)。設定はここでの選択で、比べる相手は同論文にない(C)。
  - 可換な link に限る。最小の場と、滑らかな α が 1 つ。格子は 4⁴(定数の部分と、周期的な像どうしの相互作用は L に依る。6⁴ は 1 つだけ)。SU(2) の関数は 8 区間で、普段の実行では 2 つの配位(引数 `long` で 5 つを足す)。
  - 可換でない link では、線の超立方体の項を定義していない(v1.0.6 で、候補を 1 つ作って試した。この節の「可換でない link での 't Hooft 線」の小節)。Cnf が大きい輪でどうなるか、八角形と輪 A で Mnf = 0 になる理由、交わる線は見ていない。
  - Chern–Simons 理論の framing アノマリー(4.4 節の表の「未」の項目)は別のもので、ここでは見ていない。著者には確かめていない。

**非可換ゲージ群の Villain 化へ:可換でない link での 't Hooft 線。(49) の取り方についての平均と、線の超立方体の上の共変な項**(v1.0.6。新しい関数はない。`reference/su2thooftversions_reference.py` で確認)

- **設定**(「't Hooft 線のある格子での (49) の位相」「ほかの形の 't Hooft 線」の 2 つの小節と同じ。ここでの選択):B、平坦な超立方体、平坦な超立方体の (49) の位相の和 F。
  link は、線自身の場 exp(i a σ₃)(a は Σ f² の最小)のすべての link に、左から exp(i s r n·σ) を掛けたもの(r は [−1, 1] の一様乱数、n は乱数の向き。「雑音 s」と呼ぶ)。格子は 4⁴。輪は、前の小節の八角形、長方形、A、B、C。
- **問い**:前の小節の結果 5(F は、輪の軸に対する置き方に依る)と、可換でない link では線の超立方体に置く式がなかったこと。
  雑音があると、置き方への依存は大きくなる:輪 C、雑音 0.1 で、F は +0.000181985、回転 (1 2 3) で置き直すと −0.054945989(8 区間)。
- **ここで試した 2 つの選択**(どちらも同論文のものではない):
  - **取り方についての平均**:平坦な超立方体ごとに、(49) を 96 通りの取り方(24 通りの軸の順序 × 役割 2・3 の鏡映のあり・なし。役割 1・4 の鏡映は値を変えない。v0.88.0)で計算し、符号 det を掛けて平均する。
    その和は、作り方から、格子の回転と鏡映で共変である。これは結果ではなく、試験もしていない。
  - **線の超立方体の上の項 K_h**:K_h = (1/16π) Σ(相補的な面の組 3 つ。符号は + − +)Σ(2 つの面の plaquette p、p′ の 16 組)v_p · v_p′。v_p は、着せた holonomy (−1)^B u_p の対数(|v_p| ≤ π)を、p と p′ が共有する角に置いたもの。
    相補的な面の 2 つの plaquette は、超立方体の中でちょうど 1 つの角を共有する。holonomy は、それ自身の plaquette に沿って運んでも変わらないので、道の取り方は入らない。
  - S =(平均の、平坦な超立方体の和)+(K の、線の超立方体の和)。
- **結果**:
  1. **(49) が使う立方体**。P の項は 5 つの立方体 c(n, 1)、c(n+μ̂, μ)、c(n+1̂, 1) の中の線だけで書かれるが、W の項は、面 x_μ = n_μ の上の T を c(n, μ) の中の線から取るので((48) の 1 行め)、8 つ全部を使う。
     線が超立方体の中で曲がる所では、線の 2 つの立方体が plaquette p* を共有し、残りの 6 つの立方体は球体で、p* の外で dλ = B になる符号がある(p* 以外の 1 枚では取れない)。
     その符号での (49) は、可換な link では W = 0 で、p* の内挿の取り方に依らない。可換でない link では依る:輪 C の超立方体 (1, 2, 2, 2)、雑音 0.1 で W = +0.000203、P = −0.007508。p* を第 2 の方法で内挿すると、P は変わらず、W が −0.197159 変わる。
     まっすぐ通り抜ける所では、残りの 6 つは環で、1 枚の plaquette では符号が取れない(2 枚の組が 6 通り)。(曲がる、まっすぐ)の数は、八角形 (8, 0)、輪 A (8, 0)、輪 B (10, 2)、輪 C (8, 0)、長方形 (4, 4)。
     線の超立方体で (49) をそのまま使う道は、弦を通す plaquette とその内挿を選ぶことになる。ここでは取らなかった。
  2. **可換な link では、24 通りの軸の順序についての平均で dM が消える**(32 本の link の 2 次形式として、分数で厳密)。sign(d) ×[(49) の極限]の平均は、多重線形の形 (1/π)(F₁₂F₃₄ − F₁₃F₂₄ + F₁₄F₂₃) で、16 通りの cup 積の規約の平均の 1/2π 倍である。鏡映は要らない。
     だから、平坦な超立方体の和を平均すると W̄ − Cnf になり、輪の置き方に依らない:輪 C とその回転 (1 2 3) で −0.038936267(標準の順序だけでは −0.045238737 と −0.064447737)、輪 B で +0.002611389(標準の順序だけでは +0.024805869 と +0.004958715)。
     Φ_h は、plaquette の角度 1 つずつについて 1 次式で、Φ_h(f) は Φ_h(f + π e_p) と Φ_h(f − π e_p) の平均である(10⁻¹²)。
  3. **K**。可換な link では、どの超立方体でも、16 通りの平均の cup 積の 1/2π 倍に等しい(10⁻¹²。線の 8 個の和は Cnf = 0.051208114、256 個の和は π/256)。だから可換な link では、S は Σ_全部 Φ_h(f) = W̄ に等しい(前の 2 つの小節の候補)。
     雑音があっても、K の和は SU(2) のゲージ変換と回転 (1 2 3) で変わらず、方向 1 と 2 の入れ替えで符号を変える(10⁻¹²)。輪 C の線の超立方体の和は、雑音 0.05、0.1、0.2 で 0.052643、0.056191、0.068720。
  4. **輪 C、雑音 0.1 での S**(引数 `long`)。96 通りの和は −0.092116 〜 +0.038526(標準偏差 0.024945)。平均 −0.026818374、K の和 +0.056190716、S = +0.029372342(雑音がなければ π/256 = 0.012272)。
     役割 2・3 の鏡映ごとの、24 通りの平均 4 つは −0.026799、−0.026820、−0.026815、−0.026839 で、差は 4.0×10⁻⁵ 以下(8 区間。v1.0.7 で、16 区間でもこの差が残ることを確かめた:結果 8)。
  5. **S は、F に、線の超立方体の link だけで決まる項を足したもの**(同じ配位。引数 `long`)。線の 8 個の超立方体の link(1024 本のうち 153 本)のほかを全部 1 にしても、96 通りの和はどれも 10⁻⁴ 未満しか変わらない(−5.7×10⁻⁵ 〜 +9.7×10⁻⁵。平均は −5.5×10⁻⁶、標準の順序の和は −1.6×10⁻⁵)。
     (平均 − 標準の順序の和)+ K は +0.029190。
  6. **雑音について 1 次の式 S1**。S1 = π Pf/L⁴ +(16 通りの規約の平均の、±ε/2 にずらした 2 本の輪の上の α の holonomy の和の半分)。α は、link ごとの雑音の指数の σ₃ の成分。前の小節の結果 3 の式に、雑音の σ₃ の成分を入れたもので、σ₃ の向きだけの雑音なら W̄ に等しい(10⁻¹¹)。

     | 配位 | S | S1 | S − S1 |
     |---|---|---|---|
     | 輪 C、雑音 0.1、種 20261230 | +0.029372 | +0.026382 | +0.002990 |
     | 輪 C、雑音 0.05、種 20261230 | +0.020113 | +0.019327 | +0.000786 |
     | 輪 C、雑音 0.1、種 1 | +0.055451 | +0.056216 | −0.000765 |
     | 輪 C、雑音 0.1、種 2 | +0.006479 | +0.007005 | −0.000526 |
     | 輪 B、雑音 0.1、種 20261230 | −0.041535 | −0.037278 | −0.004257 |

     雑音を半分にすると、S − S1 は 3.80 分の 1 になる(2 次の量なら 4 分の 1)。
  7. **線に沿う holonomy を回す**(まっすぐな線 2 本、a は最小。線 1 の立方体の角の 8 列の、方向 4 の link を exp(i(φ/4) n·σ) 倍する。n は σ₃ から γ 傾いた向き。回す前は、どの位相も、K も 0)。
     **v1.0.7 での訂正**:v1.0.6 は 8 区間の値だけを計算し、−φ cos γ からのずれを「試した 2 つの閉じた式のどちらでもない」と書いた。それは積分の誤差(2×10⁻⁴)だった。区間を増やすと、変化は link ごとの式に近づく。
     標準の順序の和の変化から、link ごとの式 −4 atan2(sin(φ/4) cos γ, cos(φ/4)) を引いたもの(引数 `long`。普段の実行は、γ = π/3、φ = 0.4 の 4・8・16 区間で、+0.000346、+0.000158、+0.000021):

     | γ、φ | link ごとの式 | 8 区間 | 16 区間 | 32 区間 |
     |---|---|---|---|---|
     | π/3、0.4 | −0.200501252 | +1.58×10⁻⁴ | +2.06×10⁻⁵ | +1.85×10⁻⁶ |
     | π/3、0.8 | −0.404040294 | +1.71×10⁻⁴ | +2.26×10⁻⁵ | +2.19×10⁻⁶ |
     | π/6、0.4 | −0.346698692 | +1.57×10⁻⁴ | +2.00×10⁻⁵ |  |
     | π/4、0.4 | −0.283314588 | +1.58×10⁻⁴ | +2.02×10⁻⁵ |  |
     | 5π/12、0.4 | −0.103850756 | +1.59×10⁻⁴ | +2.12×10⁻⁵ |  |
     | π/3、0.1 | −0.050007814 | +9.88×10⁻⁵ | +1.28×10⁻⁵ |  |
     | π/3、1.6 | −0.833317752 | +3.08×10⁻⁴ | +3.80×10⁻⁵ |  |
     | π/3、3.2 | −1.901730499 | +1.40×10⁻³ | +1.59×10⁻⁴ | +1.85×10⁻⁵ |
     | π/3、4.8 | −3.639557605 | +4.20×10⁻³ | +4.99×10⁻⁴ | +6.05×10⁻⁵ |

     区間を倍にするごとに、差は 7.5〜11.1 分の 1 になる。この式は、列の 4 本の回した link についての、cos(φ/4) + i sin(φ/4) cos γ の位相の和の、符号を変えたものである(σ₃、つまり線の磁束の向きを対角にする基底での、回した link の対角成分)。
     1 次では −φ cos γ。holonomy 全体の位相の式 −atan2(sin φ cos γ, cos φ)(表の最初の 2 行で −0.208329438、−0.475432625)には近づかない。
     超立方体 1 つが含む方向 4 の link は 1 つの時刻のものだけなので、変化は、4 つの時刻についての、その時刻の link の回し方の関数の和である。表は、この回し方について、その関数が対角成分の位相の符号を変えたものであることを示す。
     S(96 通りの平均。引数 `long`)の変化は、γ = π/3 の φ = 0.4、0.8 で、8 区間では −0.200313953、−0.403832808(v1.0.6 の値)、16 区間では −0.200479241、−0.404017358。式との差は、8 区間で +1.87×10⁻⁴、+2.07×10⁻⁴、16 区間で +2.20×10⁻⁵、+2.29×10⁻⁵。γ = 0 では −0.399999993(φ = 0.4。−φ)、γ = π/2 では +0.000000022(どちらも 8 区間)。
     回した配位では、取り方どうしの違いも積分の誤差である(φ = 0.4):96 通りの和の標準偏差は 8 区間で 1.50×10⁻⁴、16 区間で 1.67×10⁻⁵、4 つの平均の差は 1.9×10⁻⁵ と 1.6×10⁻⁶、標準の順序の和と S の差は −2.9×10⁻⁵ と −1.4×10⁻⁶。
     8 区間で、S と標準の順序の和が 3×10⁻⁵ で、4 つの平均どうしが 2×10⁻⁵ で合うことは、誤差の目安にならなかった(96 通りの和は、式から 1.9×10⁻⁴ ずれた平均のまわりに、1.5×10⁻⁴ でばらつく)。v1.0.7 は、ここに「取り方どうしが 4×10⁻⁵ で合う」と書いた(誤り。v1.0.8 で直した)。K は回しても 0 のまま。
  8. **区間の数を増やす**(v1.0.7。輪 C、雑音 0.1、種 20261230。引数 `long`)。役割 2・3 の鏡映ごとの、24 通りの平均 4 つ:

     | 区間 | 4 つの平均(役割 2・3 の鏡映:++、+−、−+、−−) | 差 | S |
     |---|---|---|---|
     | 4 | −0.026848548、−0.026839562、−0.026878406、−0.026766444 | 1.12×10⁻⁴ | +0.029357476 |
     | 8 | −0.026799141、−0.026819570、−0.026815469、−0.026839318 | 4.02×10⁻⁵ | +0.029372342 |
     | 16 | −0.026794294、−0.026818643、−0.026819174、−0.026842935 | 4.86×10⁻⁵ | +0.029371955 |

     8 区間から 16 区間で、4 つの平均は +4.85×10⁻⁶、+9.27×10⁻⁷、−3.71×10⁻⁶、−3.62×10⁻⁶ しか動かない。差は積分の誤差ではなく、**24 通りの軸の順序だけの平均では足りない**(v1.0.6 は、決められていないと書いた)。
     16 区間では、役割 2 の鏡映が 24 通りの平均を −2.49×10⁻⁵、役割 3 の鏡映が −2.43×10⁻⁵ 動かし、両方で −4.86×10⁻⁵。96 通りの平均は −3.87×10⁻⁷ しか動かず、S − S1 は +0.002990 のまま(個々の取り方の和は −3.93×10⁻⁵ 〜 +4.78×10⁻⁵ 動く)。
  9. **2 つの閉じた式との比較**(v1.0.8。どちらも、雑音について 1 次では S1 に等しく、可換な link では W に等しい)。D は、S1 の、雑音の指数の σ₃ の成分を、雑音の因子の対角成分(σ₃ を対角にする基底)の位相に替えたもの。KA は、K_h を、平坦かどうかによらず 256 個の超立方体の全部について足したもの(磁束ベクトルの cup 積)。S の値は引数 `long` の出力:

     | 配位 | D − S1 | KA − S1 | S − S1 | S − KA |
     |---|---|---|---|---|
     | 輪 C、雑音 0.1、種 20261230 | +1.85×10⁻⁵ | +0.000343843 | +0.002990 | +0.002646 |
     | 輪 C、雑音 0.05、種 20261230 | +2.31×10⁻⁶ | +0.000253253 | +0.000786 | +0.000533 |
     | 輪 C、雑音 0.1、種 1 | +3.57×10⁻⁵ | −0.002162879 | −0.000765 | +0.001398 |
     | 輪 C、雑音 0.1、種 2 | +3.69×10⁻⁶ | +0.000941737 | −0.000526 | −0.001467 |
     | 輪 B、雑音 0.1、種 20261230 | −2.10×10⁻⁵ | −0.005423842 | −0.004257 | +0.001167 |

     D は S1 と 3 次でしか違わない。KA は、1 次では S1 に等しい。この表の雑音 0.1 と 0.05(1 つの種)では、雑音を半分にして S − KA は 4.96 分の 1、S − S1 は 3.80 分の 1 になるが、2 つの雑音からは次数は読めない(v1.0.8 は、ここから「S とは 2 次で違う」と書いた。その根拠は結果 10)。どちらも、1 次より先では S に合わない。
     結果 7 の回し方(γ = π/3、φ = 0.4)では、KA の変化は −φ cos γ(−0.200000。10⁻⁹ で合う)で、link ごとの式の 3 次の項を持たない。D の変化は、作り方から、link ごとの式である(10⁻¹²)。
     その 3 次の項は、磁束ベクトルの cup 積からは出ず、平坦な超立方体の (49) から来る。S の、1 次より先の閉じた式は分かっていない。
     探索のときに見たこと(参照実装にはない):link を、その場所の 24 枚の plaquette から取った磁束の向きに射影する式(主軸、または最大の磁束の向き)は、S1 より悪い(S との差は 0.05 まで)。線の超立方体の角のうち、線の磁束が雑音より弱い所で、その向きが σ₃ から 1.3〜1.6 rad 傾くためである。
  10. **雑音を小さくしたとき**(v1.0.9。結果 9 の「KA は S と 2 次で違う」の根拠)。雑音を 0.1 から 0.00625 まで 4 回半分にすると(輪 C の種 20261230、1、2 と、輪 B。式だけの計算)、D − S1 は毎回 7.99〜8.02 分の 1 になる(3 次)。KA − S1 は、最後の半分で 3.78、4.13、5.80、4.05 分の 1(2 次。3 つめはまだ途中)、最初の半分では 1.36、4.84、8.10、4.34 分の 1。s² で割った KA − S1 は、雑音 0.1 で +0.0344、−0.2163、+0.0942、−0.5424、0.00625 で +0.1623、−0.1452、+0.0107、−0.4596 で、雑音 0.1 の値は 0.00625 の値の 0.21、1.49、8.8、1.18 倍である(v1.0.10。v1.0.9 は、ここに、4 つとも「雑音 0.1 では、KA − S1 は、まだ 2 次の項だけでは決まっていない」と書いた。この数からそう言えるのは 1 つめと 3 つめだけで、輪 B では、2 つの値の違いは 2 割に満たない)。
     S そのもの(輪 C、種 20261230。引数 `long` の部分 o)。差を雑音 s の 2 乗で割った値(8 区間。16 区間は、計算した所だけ):

     | 雑音 | (S − S1)/s² | 16 区間 | (S − KA)/s² | 16 区間 | (KA − S1)/s² |
     |---|---|---|---|---|---|
     | 0.1 | 0.2990 | 0.2990 | 0.2646 | 0.2646 | 0.0344 |
     | 0.05 | 0.3145 | — | 0.2132 | — | 0.1013 |
     | 0.025 | 0.3194 | 0.3212 | 0.1835 | 0.1853 | 0.1359 |
     | 0.0125 | 0.3133 | 0.3237 | 0.1599 | 0.1703 | 0.1534 |

     (KA − S1)/s² の増え方は毎回ほぼ半分になり、0.17 ほどに近づく。(S − S1)/s² は、16 区間で 0.299〜0.324:S − S1 は 2 次で、KA はその半分ほどを与える(雑音 0.0125 で 0.47)。この割合は、この輪と種での値で、一般の比ではない:雑音 0.1 での (KA − S1)/(S − S1) は、この配位で 0.115、種 1、種 2、輪 B で 2.83、−1.79、1.27 である(結果 9 の表から。高次の項を含む値。v1.0.10)。結果 9 の「S とは 2 次で違う」は、この輪と種では成り立つ。
     雑音 0.0125 では、S は 8 区間から 16 区間で +1.6×10⁻⁶ 動く(0.025 では +1.15×10⁻⁶)。前者は、上の比で 0.010 にあたる:表の最後の行の 8 区間の値は、そこまでしか当てにならない。4 つの平均の差は、雑音 0.025、0.0125 で、8 区間では 6.9×10⁻⁶、9.6×10⁻⁶、16 区間では 2.6×10⁻⁶、9.7×10⁻⁷。
     ほかの種と輪 B では、小さい雑音での S は計算していない。
- **読み方**(ここでの推論。証明ではない):
  - (49) の取り方への依存は、立方体の項の差である(v0.88.0)。平坦な和では、線の超立方体の管の境界の立方体にだけ残り、その立方体の link は線の超立方体の link である(結果 5)。可換でない link でのその項の閉じた式は分かっていない。取り方について平均すれば、その式を知らなくても共変になる。
  - 線の磁束の向き(σ₃)と可換でない部分について 1 次では、S は、可換な link の式に σ₃ の成分を入れたものである(結果 6、7)。「't Hooft 線のある格子での (49) の位相」の小節の結果 5 の読み方(電荷は、holonomy の、磁束の向きの成分に結合する)の続きにあたる。
    結果 7 の式(回した link の、磁束の向きを対角にする基底での対角成分の位相)は、1 次では σ₃ の成分になる(v1.0.7)。磁束の向きが場所ごとに違う場で、対角成分にあたるものが何かは、見ていない。
  - 残る任意性は、線の超立方体の上の、共変な局所項である(K の選び方)。
- **予想と結果**(予想は計算の前に書いた):当たりは、結果 1〜3、結果 5、結果 6 の表の 2〜5 行め(S − S1 の大きさ)、結果 7 の γ = 0 と π/2、γ = π/3 のずれの符号と φ = 0.4 での大きさ。
  外れは 2 つ:「役割 2・3 の鏡映ごとの 4 つの平均は 10⁻⁴ より大きく違う」(実際は 4.0×10⁻⁵ 以下)と、「φ を 2 倍にしたときのずれの比は 6〜10」(実際は 12.2)。
  結果 6 の表の 1 行めの S1 は、S のあとで計算した(予想ではない)。可換でない回し方のあとで 4 つの平均が 1〜2×10⁻⁵ 離れ、可換な回し方のあとでは 10⁻¹⁰ で一致することは、計算のあとで気づいた。
  v1.0.7(区間を増やした計算。予想は計算の前に書いた):13 のうち、当たり 5、一部 3、外れ 5。外れの主なもの:「4 つの平均の差は積分の誤差で、16 区間では 3 分の 1 以下になる」(実際は残る。結果 8)、「8 区間での −φ cos γ からのずれ(−3.4×10⁻⁴)は、16 区間でも残る」(実際は −4.8×10⁻⁴ になり、link ごとの式に寄る。結果 7)、「φ の 3 次の係数は、link ごとの式の半分」。
  上の「ずれの符号と φ = 0.4 での大きさ」と「ずれの比 12.2」は、8 区間の誤差を含む値についてのもので、いまは意味を持たない。回したあとの 4 つの平均の違い(1〜2×10⁻⁵)も、積分の誤差だった(結果 7)。
  v1.0.8(結果 9。予想は計算の前に書いた):5 つのうち、当たり 1(D は S1 と 3 次でしか違わない)、外れ 3(「その場所の磁束の向きへの射影か、KA が、2 次の差を説明する」。確信は 25〜35 % と書いた)、一部 1(回した配位で、最大の磁束の向きへの射影は、予想に反して link ごとの式を与えた:その配位では、ずらした輪の通る場所で、その向きが σ₃ である)。
  v1.0.9(結果 10。予想は計算の前に書いた。16 区間についての 2 つは、8 区間の値を見たあと、16 区間の計算の前に書いた):7 つのうち、当たり 5((S − S1)/s² は 0.30〜0.35、(S − KA)/s² は 0.14〜0.22、8 区間の S は 16 区間より 1〜3×10⁻⁶ 小さい、など)、外れ 1(逆の読み「KA は 2 次まで S に合う」。確信は 15 % と書いた)、一部 1(4 つの平均の差の大きさ。8 区間では積分の誤差が大きく、雑音 0.0125 で外れた。16 区間では、書いた範囲の中)。
- Wolfram Language の関数とテストはない。
- 成り立つ条件と、確かめていないこと:
  - 等級:結果 2 は、v0.88.0、v0.89.0 の式からの導出を、分数で確かめたもの(強さ 5)。結果 1、3〜10 は数値(強さ 5)。平均と K はここでの選択で、比べる相手は同論文にない(C)。
  - S の共変性は作り方によるもので、確かめた性質ではない。「どの取り方の (49) も立方体の項の和である」ことは、数値の確かめ(v0.88.0)と結果 5 に依る。証明はない。
  - 格子は 4⁴ だけ。断っていない所は 8 区間(結果 1 は等間隔の 16 区間。結果 7、8 は 4〜32 区間)。乱数は 3 つ、雑音のある輪は 2 つ。雑音 0.2 での S、八角形は見ていない。16 区間で 96 通りを計算したのは、輪 C・雑音 0.1 の 1 つの配位と、回した 2 つの配位だけ。
  - 24 通りの軸の順序だけでは足りないこと(結果 8)は、1 つの配位で見た。結果 7 の式に合うことを見たのは、1 種類の回し方(8 列を同じだけ回す。線の磁束の向きは、どこでも σ₃)だけ。link 1 本あたり 0.8、1.2 回した場合(表の最後の 2 行)は、32 区間でも差がまだ縮んでいる途中で、極限が式であることは外挿である。
  - 位相が π に近い荒い場では、取り方についての平均が決まらない(ここでは位相は 0.07 未満)。計算の量は、1 つの取り方の 96 倍。
  - S の、雑音について 2 次の項を与える閉じた式は、分かっていない(結果 9、10)。S の 2 次の係数を見たのは、1 つの輪と種だけである。どの link の雑音が 2 次を作るか、磁束の向きが場所ごとに違う場で結果 7 の対角成分にあたるもの、K のほかの選び方、交わる線、SU(N) は見ていない。著者には確かめていない。

**非可換ゲージ群の Villain 化へ:電荷の飛ぶ大きさでの instanton の Wilson 作用**(v1.0.10。新しい関数はない。`reference/su2action_reference.py` で確認)

- **計算したもの**:「instanton の中心の位置と、電荷の飛ぶ大きさ」の小節(v0.85.0)の場の族(特異ゲージ、像なし。周期的な格子 L⁴ の境界で切り取る)の Wilson 作用を、連続理論の instanton の作用で割ったもの。S/8π² = (1/2π²) Σ_p (1 − tr u_p/2)(β = 4/g² の作用 β Σ_p (1 − tr u_p/2) を、8π²/g² で割った)。
  中心は格子のまん中に置く(4⁴ での中心を、各方向に (L − 4)/2 ずらす)。格子を 1 周する面(場の切り取りを見る面。以下「つなぎ目」)の分は、別に出す。Q_s の飛ぶ大きさは L に依らない(v0.85.0)が、作用は依る。
- **比べる数**:SU(2) の 1 ループの格子間隔 a ∝ exp(−3π²β/11)(b₀ = 11/(24π²) から)を使うと、大きさが格子間隔ほどで作用が s × 8π²/g² の配位の、物理的な体積あたりの密度は、a⁻⁴ exp(−s 8π²/g²) = exp((6/11 − s) 8π²/g²) に比例する。s < 6/11 = 0.5455 なら、連続極限で増える。
  DeGrand–Hasenfratz–Zhu(Nucl. Phys. B 475 (1996) 321、arXiv:hep-lat/9603015。読んだのは、この条件を述べる所)は、電荷を持つ小さい配位(dislocation)の作用の最小について、この形の条件を述べ、Pugh–Teper(Phys. Lett. B 224 (1989) 159)と Göckeler–Kronfeld–Laursen–Schierholz–Wiese(Phys. Lett. B 233 (1989) 192)を引く。あとの 2 つは開いていない。
  この条件は、その電荷を持つ配位の作用の最小についてのものである。ここで見るのは 1 つの族だけなので、下の値は、その最小の上限にあたる。
- **結果**(予想を先に書いた。13 のうち 3 つが外れ、1 つは一部だけ当たった。面はすべて ξ = +。値は S/8π²):
  1. **Q_s が 1 から 0 に飛ぶ大きさでの作用**(ρ は v0.85.0 の値を 4 桁にしたもの。参照実装は、二分法の値 0.90776、0.75510、0.55802 と合うことを見る):

     | 中心の位置 | ρ | 4⁴ | 8⁴ | 12⁴ | 16⁴ | 24⁴(`long`) |
     |---|---|---|---|---|---|---|
     | 超立方体の中心 | 0.9078 | 0.7741 | 0.6957 | 0.6864 | 0.6841 | 0.6830 |
     | 立方体の中心 | 0.7551 | 0.6470 | 0.6027 | 0.5981 | 0.5969 | 0.5964 |
     | 面の中心 | 0.5580 | 0.5034 | 0.4874 | 0.4859 | 0.4856 | 0.4854 |

     | つなぎ目の分 | 4⁴ | 8⁴ | 12⁴ | 16⁴ | 24⁴(`long`) |
     |---|---|---|---|---|---|
     | 超立方体の中心 | 0.1479 | 0.0170 | 0.0047 | 0.0019 | 0.0005 |
     | 立方体の中心 | 0.0878 | 0.0085 | 0.0023 | 0.0009 | 0.0003 |
     | 面の中心 | 0.0339 | 0.0027 | 0.0007 | 0.0003 | 0.0001 |

     6/11 = 0.5455 と比べると、どの L でも、超立方体の中心と立方体の中心では上、面の中心では下である。つなぎ目の分は、4⁴ で 0.034〜0.148、16⁴ で 0.002 以下。16⁴ から 24⁴ で、値は 0.0012 以下しか動かない。
     面の 1 − tr/2 の最大は 0.2222、0.5000、2.0000(16⁴)。作用の ρ についての傾き(8⁴)は 0.83、1.00、1.24。
  2. **作用は ρ とともに増える**(12⁴。つなぎ目の分を含む):

     | 中心の位置 | ρ = 0.3 | 0.6 | 0.9 | 1.2 |
     |---|---|---|---|---|
     | 超立方体の中心 | 0.0494 | 0.3577 | 0.6802 | 0.8487 |
     | 立方体の中心 | 0.0687 | 0.4214 | 0.7179 | 0.8604 |
     | 面の中心 | 0.1268 | 0.5352 | 0.7654 | 0.8732 |
     | link の中点 | 0.6353 | 0.7361 | 0.8212 | 0.8866 |
     | 格子点 | 0.0211 | 0.2147 | 0.5958 | 0.9970 |

     作用が 6/11 になる大きさ(12⁴。`long`)は、超立方体の中心で 0.7571、立方体の中心で 0.7043、面の中心で 0.6093(格子点では 0.8637)。超立方体の中心と立方体の中心では、飛ぶ大きさ(0.9078、0.7551)より小さい:Q_s = 1 の側では、作用は 6/11 より上にある。
     面の中心では、飛ぶ大きさ(0.5580)より大きい:ρ が 0.5580 と 0.6093 の間では、Q_s = 1 で、作用は 6/11 より下にある。
     見たのは ρ = 1.2 までである(8⁴ で ρ を 0.1 から 1.2 まで 0.05 刻みにしても、5 つの位置とも増える。増分の最小は、超立方体、立方体、面の中心、link の中点、格子点の順に +0.0031、+0.0045、+0.0097、+0.0021、+0.0012。`long`)。ρ = 2、5、10 では作用はさらに大きいが、そこで増えるのはつなぎ目の分である:12⁴、超立方体の中心で 1.031、2.649、7.956、うちつなぎ目の分が 0.096、1.894、7.660。つなぎ目を除いた分は 0.935、0.756、0.296 と減る(v1.0.11。v1.0.10 は、この断りなしに「Q_s = 1 の側では、作用は 6/11 より上にある」と書いた。これらの大きい ρ では、それは、つなぎ目を含む、周期的な格子の上の作用について成り立つ)。
  3. **link の中点**(Q_s は、v0.85.0 で試したどの ρ でも 1):ρ = 0.02、0.05 で 0.607928、0.607966(12⁴)。ρ → 0 の極限は、1 本の link だけが −1 の場の作用 6/π² = 0.607927(6 つの面が −1)で、作用はそこから ρ とともに増える。この位置では、作用は 6/11 より下がらない。
  4. **格子点**(Q_s は、v0.85.0 で試したどの ρ でも 0):作用は、ρ = 0.3 で 0.0211、1.2 で 0.9970(12⁴)。電荷がないので、6/11 と比べる対象ではない。
  5. **途中の位置**(超立方体の中心から 4 つの位置へ向かう線分の上。その超立方体の位相が π を通る大きさ(v0.85.0)での作用。12⁴):

     | 線分の上の位置 | 立方体の中心へ | 面の中心へ | link の中点へ | 格子点へ |
     |---|---|---|---|---|
     | 1/4(`long`) | 0.6848 | 0.6837 | 0.6827 | 0.6821 |
     | 1/2(`long`) | 0.6776 | 0.6727 | 0.6739 | 0.6831 |
     | 3/4(`long`) | 0.6550 | 0.6364 | 0.6615 | 0.7651 |
     | 7/8 | 0.6322 | 0.5885 | 0.6481 | 0.9038 |
     | 端 | 0.5981 | 0.4859 | 飛ばない(ρ → 0 で 0.6079) | 電荷は 0 |

     超立方体の中心では 0.6864。飛ぶ大きさは、7/8 の所で 0.79360、0.65977、0.48809、0.30988(v0.85.0 の値と合う)。見た位置のうち、飛ぶ大きさでの作用が 6/11 より下なのは、面の中心だけである。格子点へ向かうと、飛ぶ大きさは小さくなるのに、作用は増える。
  6. **大きい instanton**(規格化の確認):ρ = 2、16⁴、中心は超立方体の中心で、0.9856(つなぎ目の分 0.0412。それを除くと 0.9443)。
- **読み方**(ここでの推論。確かめたのは、上の数値だけである):
  - 中心が超立方体の中心(v0.84.0 からの「0.908」)と立方体の中心では、電荷が飛ぶ所の作用は、上の数え方の 6/11 より上にある(16⁴ で 0.6841、0.5969)。
  - この族の中に、Q_s = 1 で、Wilson 作用が連続理論の instanton の 6/11 より小さい配位がある(中心が面の中心で、ρ が 0.5580 と 0.6093 の間。下の端で、16⁴ の作用は 0.4856)。
    したがって、Q_s = 1 の配位の作用の最小は 0.486 × 8π²/g² 以下で、上の数え方の条件(最小が 6/11 より上)は、Wilson 作用と Q_s の組では満たされない。
  - ただし、これらの配位では、中心の面の holonomy が −1 に近く(ρ = 0.5580 で 1 − tr/2 = 2)、ξ = + の内挿が定まらなくなる所のすぐそばにある。Q_s は、面をすべて第 1 の方法で内挿した鞍点での値である。
    同論文の形式では、そこに、面の 2 通りの内挿と補助の変数についての和が入る(「面の第 2 の内挿でつながる 2 つの電荷」の小節と、「重みと、鞍点の外の変数」の小節:そこで選んだ重みでは、link を固定したときの電荷の分布は、飛ぶ所を連続に通る)。その和を入れたときの電荷は、v1.0.11 で、v1.0.3 の重みについて計算した(この節の「作用が 6/11 より下の場での、重みと電荷」の小節)。
- **予想と結果**(`predictions-action.txt` は探索の作業場所にあり、レポジトリにない。予想は、それぞれの計算の前に書いた):13 のうち、当たり 9、外れ 3、一部 1。
  外れ:「超立方体の中心で、飛ぶ所の作用は 0.40〜0.545(6/11 より下)」(12⁴ で 0.686。確信は 60 % と書いた)、「立方体の中心で 0.30〜0.545」(0.598。75 %)、「link の中点の作用は、ρ が 0.2 と 0.8 の間に、0.60 より小さい最小を持つ」(作用は ρ とともに増え、下限は ρ → 0 の 6/π²)。
  一部:格子点の作用(小さい ρ で 0 に近いことは当たり。「ρ = 1 で 0.3〜0.7」は、探索のときの 8⁴ の値で外れた。その値は参照実装にない)。
  当たりの主なもの:面の中心で 6/11 より下(0.25〜0.545 と書いた。12⁴ で 0.486)、3 つの位置の順序、link の中点の極限 6/π²、4⁴ と 12⁴ の差、線分の上での値の並び方。
  計算の前に、「3 つとも 6/11 より上なら、この族の電荷の飛びは、その数え方の閾値より下では起こらない。下なら起こる」と書いていた。結果は、中心の位置に依る。
- Wolfram Language の関数とテストはない。
- 成り立つ条件と、確かめていないこと:
  - 等級:数値(強さ 5)。比べる相手は同論文にない(C)。link の中点の極限 6/π² だけは、閉じた形である。
  - 1 つの族(特異ゲージの instanton を切り取った場)だけで、作用を下げる操作(最小化、cooling)はしていない。ここの値は、Q_s = 1 の配位の作用の最小の上限で、最小そのものではない。
  - 6/11 は 1 ループの数え方で、前の因子は入っていない。DeGrand 他の論文は、条件を述べる所だけを読んだ。1989 年の 2 つの論文は開いていない。文献にある、ほかの電荷の定義での dislocation の作用の値とは、比べていない。同論文(Zhang–Chen)が dislocation について述べているかどうかは、確かめていない。
  - 面はすべて ξ = +。Q_s は鞍点での値で、重みと補助の変数の和は入っていない(読み方の 3 つめ。v1.0.11 の小節で、面 p0 の内挿と整数の和を入れた)。
  - 場を境界で切り取っているので、作用は L に依る。見たのは 4⁴ から 16⁴(`long` で 24⁴)。周期的な像を足した場、正則ゲージの場は見ていない。
  - 中心の位置は、5 つの位置と、超立方体の中心からの 4 本の線分の上の 16 点だけ。面の中心から、ほかの向きにずらした位置は見ていない。作用が ρ とともに増えることは、5 つの位置の 4 つの ρ と、8⁴ の 0.05 刻み(`long`)で見ただけである(ρ は 1.2 まで)。
  - `long` の値(24⁴、線分の 1/4〜3/4、作用が 6/11 になる大きさ)には assert がない。著者には確かめていない。

**非可換ゲージ群の Villain 化へ:作用が 6/11 より下の場での、重みと電荷**(v1.0.11。読み方と断りは v1.0.12 と v1.0.13 で直した。全部を足した値(結果 3)は v1.0.14、その比の c と P(Q = −1) は v1.0.15。新しい関数はない。`reference/su2window_reference.py` で確認)

- **問い**:「電荷の飛ぶ大きさでの instanton の Wilson 作用」の小節(v1.0.10)で、中心が面 p0 の中心、ρ が 0.5580 と 0.6093 の間の場(以下「窓」)は、Q_s = 1 で、Wilson 作用が連続理論の instanton の 6/11 より下だった。Q_s は、面をすべて第 1 の方法で内挿し、立方体の角度を鞍点に、超立方体の整数を 0 に置いた値である。
  ほかの変数(面 p0 の 2 通りの内挿とその向き、超立方体の整数)を、「重みと、鞍点の外の変数」の小節(v1.0.3)で選んだ重みで足すと、これらの場の電荷はどうなるか。
- **重み**(v1.0.3 の選択。同論文は形を与えない):W₄ = exp(−κ q²)、κ = 20。面 p0 の第 1 の内挿に f₊ = (2 + tr u_p)/4、第 2 の内挿に c (2 − tr u_p)/4。λ を与えたときは、p0 を含む 4 つの立方体の因子 exp(2λ m₋)(角度を鞍点に置いた W₃)も、2 通りの内挿の重みに入れる。
  κ、λ、c は決まった数で、結合定数に依らない。
- **結果**(予想を先に書いた。12 のうち 2 つが外れ、1 つは一部だけ当たった。4⁴。第 2 の内挿の向きは 104 個):
  1. **P(Q = 1)、立方体の角度を鞍点に置いた部分和**(面 p0 の 2 通りの内挿、第 2 の内挿の向き、p0 を含む 4 つの超立方体の整数を足した。全部を足した値は結果 3(v1.0.14)。P(Q = 1) は 4⁴ の上の値。最初の行は、Q_s が飛ぶ大きさ 0.5580 の下で、Q_s = 0。作用が 6/11 より上なのは、12⁴ では最後の行、4⁴ では ρ = 0.600 からの 3 行。ρ = 0.554、0.562 の行、4⁴ の作用の列、第 1 の内挿だけの列は v1.0.12):

     | ρ | S/8π²(12⁴) | S/8π²(4⁴) | f₊ | 第 1 の内挿だけ | 第 2 の内挿だけ | c = 1 | c = 0.1 | c = 0.01 | c = 0.001 | c = 1、λ = 5 |
     |---|---|---|---|---|---|---|---|---|---|---|
     | 0.554(`long`) | 0.4810 | 0.4980 | 0.00013 | 0.00000 | 0.00236 | 0.00236 | 0.00235 | 0.00231 | 0.00193 | 3.6×10⁻⁸ |
     | 0.562(`long`) | 0.4908 | 0.5088 | 0.00012 | 0.99995 | 0.00268 | 0.00269 | 0.00273 | 0.00317 | 0.00755 | 8.7×10⁻⁸ |
     | 0.570(`long`) | 0.5005 | 0.5194 | 0.00109 | 0.99995 | 0.00291 | 0.00296 | 0.00338 | 0.00757 | 0.04759 | 9.8×10⁻⁸ |
     | 0.580(`long`) | 0.5123 | 0.5325 | 0.00360 | 0.99995 | 0.00330 | 0.00347 | 0.00498 | 0.01992 | 0.14785 | 1.2×10⁻⁷ |
     | 0.590 | 0.5239 | 0.5454 | 0.00748 | 0.99996 | 0.00378 | 0.00417 | 0.00762 | 0.04091 | 0.28179 | 1.5×10⁻⁷ |
     | 0.600(`long`) | 0.5352 | 0.5580 | 0.01263 | 0.99996 | 0.00427 | 0.00498 | 0.01139 | 0.07123 | 0.42140 | 2.0×10⁻⁷ |
     | 0.609(`long`) | 0.5451 | 0.5692 | 0.01828 | 0.99996 | 0.00479 | 0.00593 | 0.01603 | 0.10683 | 0.53546 | 2.7×10⁻⁷ |
     | 0.620(`long`) | 0.5569 | 0.5827 | 0.02639 | 0.99996 | 0.00553 | 0.00737 | 0.02358 | 0.16063 | 0.65078 | 4.3×10⁻⁷ |

     **列の定義**(v1.0.13):どの列も、立方体の角度は鞍点に置き、整数は p0 を含む 4 つの超立方体だけで足している(ほかの整数は 0)。c の 4 つの列は、2 通りの内挿を、面の因子(f₊ と c (2 − tr u_p)/4)だけで重みづける:W₃ の鞍点での値 exp(2λ m₋) を内挿の重みに入れない選択で、「重みと、鞍点の外の変数」の小節の W₃ とは違う(v1.0.14 で書いた。Code の指摘)。最後の列は、それに、4 つの立方体の因子 exp(2λ m₋) を λ = 5 で掛ける。どの列も、ほかの変数(残りの整数、立方体の角度)を全部足した確率ではない。
     第 1 の内挿だけの値は、飛ぶ大きさの上で 0.99995〜0.99996。下の ρ = 0.554 では 2.6×10⁻⁸(整数を通して。表では 0.00000。v1.0.12 は「下で 0」と書いた。`long`。v1.0.13)。第 2 の内挿だけの値は 0.0024〜0.0055 で、ρ について連続である。c = 1 での第 1 の内挿の重みの割合は、ρ = 0.57 から 0.62 で 0.00005〜0.0018 で、f₊(0.0011〜0.026)の 10 分の 1 より小さい(第 1 の内挿では、p0 を含む 4 つの超立方体が a = 位相/2π ≈ 0.21〜0.22 ずつを持ち、W₄ で軽くなる)。⟨Q²⟩ と P(Q = 1) の差は 10⁻⁷ より小さい(ρ = 0.59)。
     Q_s = 1 で、12⁴ での作用が 6/11 より下の 6 つの ρ(0.562〜0.609)で、c の 4 つの列の値は 0.0027(c = 1、ρ = 0.562)から 0.54(c = 0.001、ρ = 0.609)まで、λ = 5 の列の値は 8.7×10⁻⁸ から 2.7×10⁻⁷ まで。
     **ほかの整数を足すと**(v1.0.13。v1.0.11 と v1.0.12 は、λ = 5 の列を下の端として、P(Q = 1) が、選択(c、λ)で約 10⁻⁷ から 0.54 まで変わる、と書いた。その列は、ほかの変数を足した確率ではない。Code が見つけた):立方体の角度を積分し(「重みと、鞍点の外の変数」の小節の Gauss 近似。参照実装の `all_gaussian`)、256 個の超立方体のどれかの整数を 1 つ増やすと、その重み ÷ 変えない重みは、κ = 20、λ = 5 で 3.2×10⁻³、λ = 20 で 1.6×10⁻⁵(ρ = 0.59、第 2 の内挿の向き (52.5°, 33.75°)。整数 0 での電荷は 0 で、1 つ増やすと 1)。何もない場では 3.0×10⁻³、1.4×10⁻⁵(256 × exp(−κ M_ii)。結果 2)。λ = 5 の値は、λ = 5 の列(ρ = 0.59 で 1.5×10⁻⁷)の 1 万倍より大きい(v1.0.13 は、ここで c = 1 の列とも比べて「同じ程度」「100 分の 1 より小さい」と書いた。c の列は W₃ の選択が違うので、その 2 文は取り下げた。全部を足した値は結果 3。v1.0.14)。この重みは、超立方体についての和である(4⁴ では 256 個。大きい格子では計算していない)。第 1 の内挿(整数 0 での電荷は 1)で、整数を 1 つ減らす重み ÷ 変えない重みは、λ = 5 で 4.6×10⁻²、λ = 20 で 9.5×10⁻⁴。
     **c = 1 の値は、これらの場に特有ではない**(v1.0.12。v1.0.11 は「窓の場は…電荷 1 を持つ」と書いた):第 2 の内挿の分は、ρ = 0.554、0.562、0.57、0.58、0.59、0.60、0.609、0.62 の順に 100 %、100 %、98 %、95 %、91 %、86 %、81 %、75 % で(`long`。ρ = 0.59 では 0.00417 のうち 0.00378。v1.0.12 は「そのほとんど」と書いた。v1.0.13 で数にした)、Q_s = 0 の側の ρ = 0.554 でも 0.00236 である。第 1 の内挿が効くのは、c を小さくしたとき(c = 0.001 の列は、ρ = 0.554 の 0.00193 から 0.562 の 0.00755 に上がる)。
     **格子の大きさ**(v1.0.12。v1.0.11 は書いていなかった):作用が 6/11 になる ρ は、4⁴ で 0.5901、8⁴ で 0.6075、12⁴ で 0.6093。P(Q = 1) を計算した 4⁴ の上では、ρ = 0.600、0.609 の場の作用(0.5580、0.5692)は 6/11 より上で、下なのは 0.590(0.5454)まで。
     **向きの格子**(v1.0.12):第 2 の内挿の向きを 416 個にすると、ρ = 0.59 で、c = 1 は 0.00417 から 0.00404 に(3.1 %)、c = 0.1、0.01、0.001 は 0.00752、0.04097、0.28275 に(1.3 %、0.1 %、0.3 %)、第 2 の内挿だけの値は 0.00378 から 0.00365 に(3.4 %)変わる(`long`)。表の下の桁は、収束していない。1664 個にすると、c = 1 は 0.00406(416 個から 0.5 %。レポジトリの外の計算:Code と、こちらの確かめ。v1.0.13)。
  2. **電荷 1 の、W₄ の指数 ÷ κ**(第 1 の内挿、整数は 0。a は超立方体の位相 ÷ 2π。Σa² は、立方体の角度を鞍点に置いた値。a·Ma は、角度を v1.0.3 の Gauss 近似で積分した値(|ν_c| = m₋)。Q は a の和):

     | 中心の位置 | ρ | Q | S/8π²(12⁴) | Σa² | a·Ma(κ/λ = 0.25) | a·Ma(κ/λ = 1) | a·Ma(κ/λ = 4) |
     |---|---|---|---|---|---|---|---|
     | 面の中心 | 0.570(`long`) | 1.0010 | 0.5005 | 0.1909 | 0.1841 | 0.1667 | 0.1229 |
     | 面の中心 | 0.590 | 1.0011 | 0.5239 | 0.1848 | 0.1782 | 0.1614 | 0.1192 |
     | 面の中心 | 0.609(`long`) | 1.0012 | 0.5451 | 0.1788 | 0.1725 | 0.1563 | 0.1155 |
     | 超立方体の中心 | 0.920 | 1.0012 | 0.6959 | 0.2426 | 0.2308 | 0.2022 | 0.1388 |
     | 超立方体の中心 | 0.950(`long`) | 1.0012 | 0.7180 | 0.2117 | 0.2016 | 0.1771 | 0.1223 |
     | 超立方体の中心 | 1.200(`long`) | 1.0018 | 0.8487 | 0.0670 | 0.0645 | 0.0584 | 0.0436 |
     | 立方体の中心 | 0.760(`long`) | 1.0022 | 0.6028 | 0.2364 | 0.2266 | 0.2022 | 0.1441 |
     | 立方体の中心 | 0.780(`long`) | 1.0024 | 0.6218 | 0.2221 | 0.2130 | 0.1902 | 0.1358 |
     | link の中点 | 0.300(`long`) | 1.0001 | 0.6353 | 0.1223 | 0.1186 | 0.1088 | 0.0831 |

     何もない場(link がすべて 1)の上に整数を 1 つ置いたときの値は、M_ii = 0.9521、0.8345、0.5672(κ/λ = 0.25、1、4)。
     κ = λ = 20 では、その整数 1 つの重みは exp(−κ M_ii) = 5.6×10⁻⁸(1 つの超立方体について。4⁴ の 256 個では、256 倍して 1.4×10⁻⁵。v1.0.12)。κ = 20、λ = 5 では 1.2×10⁻⁵(256 倍して 3.0×10⁻³。v1.0.13)。
  3. **全部を足した P(Q = 1)**(v1.0.14。ρ = 0.59、κ = 20、4⁴。すべての立方体の角度を「重みと、鞍点の外の変数」の小節の Gauss 近似で積分し、面 p0 の 2 通りの内挿、104 個の向き、256 個の超立方体のどれか 1 つの整数の変更を足した。Code が、v1.0.13 の確認のときにレポジトリの外で計算した。こちらでも、密行列の別の計算で同じ値を得てから、参照実装に入れた(確かめ f)):

     | W₃ | λ | c = 1 | c = 0.1 | c = 0.01 | c = 0.001 |
     |---|---|---|---|---|---|
     | v1.0.3 の小節のまま(鞍点での値が、内挿の重みに入る) | 5 | 3.18×10⁻³ | 3.18×10⁻³ | 3.19×10⁻³ | 3.27×10⁻³ |
     | v1.0.3 の小節のまま | 20 | 1.52×10⁻⁵ | 1.52×10⁻⁵ | 1.52×10⁻⁵ | 1.52×10⁻⁵ |
     | 鞍点での値で割る(c の列の選択。目安。`long`) | 5 | 4.1×10⁻² | 5.6×10⁻² | 1.8×10⁻¹ | 6.4×10⁻¹ |
     | 鞍点での値で割る(目安。`long`) | 20 | 1.6×10⁻² | 2.6×10⁻² | 1.1×10⁻¹ | 5.2×10⁻¹ |

     W₃ を v1.0.3 の小節のまま使うと、P(Q = 1) は整数から来る:c = 1 で、第 1 の内挿の分は 8.6×10⁻⁸、整数 0 での電荷が 1 の向きの分は 9.2×10⁻⁷、整数を 1 つ変えた分は 3.18×10⁻³(λ = 5。λ = 20 では 3.6×10⁻²³、2.2×10⁻²²、1.52×10⁻⁵)。c = 1 では、何もない場の値 256 × exp(−κ M_ii)(結果 2)の 1.05 倍である(λ = 5 でも 20 でも)。c = 0.001、λ = 5 では 1.08 倍で、第 1 の内挿の分が 8.6×10⁻⁵ になる(v1.0.15。v1.0.14 は、c を書かずに 1.05 倍と書いた。Code の指摘)。
     表の 8 つの ρ(0.554〜0.62)では、c = 1 で、λ = 5 が 3.09×10⁻³〜3.21×10⁻³、λ = 20 が 1.47×10⁻⁵〜1.54×10⁻⁵(`long`)。向きを 416 個にしても、ρ = 0.59、c = 1 の値は 3.18×10⁻³、1.52×10⁻⁵ のまま(`long`)。
     P(Q = −1) は、ρ = 0.59、c = 1 で、λ = 5 が 3.07×10⁻³、λ = 20 が 1.47×10⁻⁵(同じ和での P(Q = 1) は 3.18×10⁻³、1.52×10⁻⁵):電荷が整数から来る、という読み方に合う(v1.0.15。Code の指摘)。
     W₃ を鞍点での値で割った 2 行(c の列と同じ選択)は、目安である:c = 1 の値の 79 %、78 % が、m₋ < 0.3 の立方体のある向きから来ていて、そこでは Gauss 近似を確かめていない。向きを 416 個にすると、c = 1 の値は 4.09×10⁻² から 4.00×10⁻² に、1.64×10⁻² から 1.57×10⁻² に変わる(`long`)。
     成り立つ範囲:Gauss 近似(この場では、正確な W₃ と比べていない)。整数の変更は 1 つまで。4⁴。
- **読み方**(v1.0.12 で書き直した。v1.0.11 は「…前の因子になるだけで、6/11 との比較は変わらない」と書いた。後半は成り立たない。Code が見つけた):
  1. この重みでは、窓の場が電荷 1 を持つ確率は、結合定数に依らない数である(κ、λ、c が決まった数なので)。窓の場については、v1.0.10 の 1 ループの数え方の、前の因子になる。
  2. しかし、ほかの変数(面 p0 の第 2 の内挿と、整数)を足すと、作用のもっと小さい場も、0 でない、結合定数に依らない確率で電荷 1 を持つ。Q_s = 0 の側の ρ = 0.554 で、c = 1 の P(Q = 1) は 0.00236(結果 1 の表。面 p0 の第 2 の内挿による)。「重みと、鞍点の外の変数」の小節の結果 3 の表では、ρ = 0.42 で 0.0003。何もない場(作用 0。第 2 の内挿の重みは 0)でも、整数 1 つを 1 つの超立方体に置く重みは exp(−κ M_ii) = 5.6×10⁻⁸ である(κ = λ = 20。λ = 5 なら 1.2×10⁻⁵。結果 2)。ρ = 0.59 の場そのものでも、全部を足した P(Q = 1) は、W₃ を v1.0.3 の小節のまま使えば、c = 1 で、何もない場の値の 1.05 倍である(結果 3。v1.0.14。c = 0.001、λ = 5 では 1.08 倍:v1.0.15)。
  3. だから、ここで選んだ、決まった数の重みでは、ほかの変数を足した電荷について、「電荷 1 を持ちうる場の作用の最小」は 0 である。作用を 6/11 と比べる数え方は、足した電荷には、そのままでは当てはまらない。何が言えるかは、重みが結合定数にどう依るかで決まる。同論文は重みの形を与えておらず、著者には確かめていない。
- **予想と結果**(`predictions-weights-window.txt` は探索の作業場所にあり、レポジトリにない。予想は計算の前に書いた):12 のうち、当たり 9、外れ 2、一部 1(当たりのうち 2 つは、この小節に書いた結果についてのものではない)。
  外れ:c = 0.001 での P(Q = 1)(ρ = 0.57 で 0.3〜0.7、0.609 で 0.85 より上、と書いた。実際は 0.04759、0.53546。2 通りの内挿を f₊ と c f₋ だけで比べ、W₄ の因子を落としていた)、超立方体の中心、ρ = 1.2 の Σa²(0.10〜0.22 と書いた。0.0670)。
  一部:超立方体の中心、ρ = 0.92(Σa² は 0.25〜0.30 と書いて 0.2426、a·Ma は 0.20〜0.25 と書いて 0.2022)。
  当たりの主なもの:c = 1 での P(Q = 1) が 0.002〜0.02 で ρ とともに増えること、第 1 の内挿の割合が 0.03 より小さいこと、M_ii が 0.83〜0.85(κ = λ)、窓の場の Σa² と a·Ma の幅。
- Wolfram Language の関数とテストはない。
- 成り立つ条件と、確かめていないこと:
  - 等級:数値(強さ 5)。比べる相手は同論文にない(C)。重みの形は、こちらの選択である。
  - 結果 1 で足したのは、面 p0 の内挿とその向き、p0 を含む 4 つの超立方体の整数だけである(v1.0.3 の面の族の計算と同じ。立方体の角度は鞍点)。結果 3 では、立方体の角度の積分(Gauss 近似)と、256 個の整数のどれか 1 つの変更も足した(v1.0.14)。ほかの面の ξ、整数を 2 つ以上変える項、Gauss 近似を越える角度の積分は、足していない。
  - W₄ の指数は、第 1 の内挿で整数が 0 の取り方のもの。第 2 の内挿で電荷 1 になる取り方の指数は、出していない(κ = 20 での重みだけ)。Gauss 近似は、v1.0.3 で λ = 20 について確かめたもの。
  - 4⁴ だけ(位相は局所的で、ほかの超立方体の和は 4⁴ の値)。場は 1 つの族。W₂ のほかの形(f の冪など)、ほかの κ は見ていない。結合定数に依る重みは、試していない。4⁴ の上では、作用が 6/11 より下なのは ρ = 0.590 まで(結果 1)。
  - 結果 1 の「ほかの整数を足すと」の値(v1.0.13)は、内挿を 1 つに決めて、整数を 1 つだけ変える重みを、変えない重みで割った比である。全部の変数を足した確率ではなく、整数を 2 つ以上変える項は入っていない。Gauss 近似と正確な W₃ の差は、この場では確かめていない(「重みと、鞍点の外の変数」の小節の見積もりは、超立方体の族についてのもの)。
  - `long` の値には assert がない。著者には確かめていない。
  - v1.0.11 の誤りと不足(v1.0.12 で直した。Code が、v1.0.11 の確認のときに見つけた):読み方の「6/11 との比較は変わらない」。c = 1 の値を、窓の場の性質のように書いたこと。4⁴ での作用と、向きの格子の誤差を書かなかったこと。
  - v1.0.12 の誤りと不足(v1.0.13 で直した。Code が、v1.0.12 の確認のときに見つけた):λ = 5 の列を、ほかの変数を足した確率の下の端として書いたこと(表のどの列も、角度を鞍点に置き、整数を 4 つだけ足した値である)。「ほとんどが第 2 の内挿のもの」「飛ぶ大きさの下で 0」という言い方(数にした)。
  - v1.0.13 の誤りと不足(v1.0.14 で直した。Code が、v1.0.13 の確認のときに見つけた):ほかの整数を足すぶんの重みを、W₃ の選択が違う c = 1 の列と比べたこと(全部を足した値が c = 1 の列に近い、と読める)。「重みと、鞍点の外の変数」の小節の「λ = 5 で 0.00005 未満」に、整数を 4 つだけ足した値であることを書いていなかったこと。
  - v1.0.14 の誤りと不足(v1.0.15 で直した。Code が、v1.0.14 の確認のときに見つけた):「何もない場の値の 1.05 倍」に c を書かなかったこと(c = 1 での値。c = 0.001、λ = 5 では 1.08 倍)。「重みと、鞍点の外の変数」の小節に足した断りが、数を λ = 5 だけで示していたこと。CHANGELOG の 1.0.14 の項が、取り下げた 2 文のあった場所に、v1.0.13 の参照実装の説明文を挙げなかったこと。参照実装の `whole_way` の説明文が、対数の重みを「第 1 の内挿に対する比」としていたこと(行列式と m₋ の因子だけがそうで、指数の部分には、全部の取り方に共通の定数が残る。確率は変わらない)。

## 4. 検証の強さと独立性

### 4.1 検証の強さ

検証結果には、どの強さで通ったかを `"Strength"` に残す。

1. **構成による保証**:自由 operad は接ぎ木なので公理が構造的に成り立つ。
   テストは実装の誤り検出用。
2. **有限全数検査**:有限な operad・代数・圏は、全組合せを調べる。その範囲では証明である。
   `OperadAxiomCheck`、`PentagonQ`、`HexagonQ`、`BarCocycleQ`。
   生成元と関係式による operad では、arity ごとのイデアルの階数の計算がこれにあたる。
   `OperadZeroQ` が True を返せば、その恒等式は関係式から従う(その arity での証明)。
3. **記号的恒等式**:一般の cochain の値、一般の little cubes の端点は独立な変数になる。
   cochain 演算は局所的で並進不変なので、記号的な基点 1 か所での検査が、その次元のすべての
   超立方格子・すべての可換な係数環での証明になる。`CochainEqualQ`、`LittleCubesOperad`。
4. **合流性**:有限表示の operad は、critical pair が現れる arity までの局所合流性の検査で
   正規形が全 arity で確定する。`OpLocallyConfluentQ`。
   位相つきの合流性が五角形方程式である。`MacLaneCoherenceQ`。
5. **与えた格子・配位での確認**:格子の大きさと配位を決めて計算し、値を比べる。
   記録するのは、格子、配位(乱数なら種)、算術の種類(整数・有理数の厳密な計算か、浮動小数点か。後者は許容誤差)。
   その格子・その配位についての確認であり、ほかの格子、連続極限、熱力学極限については何も言わない。
   operad の検査関数に要素を渡したときの `"Strength"`(「over the supplied elements, …」)も、渡したものだけを調べたという意味で同じ性格である。
6. **配位の集まりについての統計的な確認**:配位の作り方、数、分布、失敗の割合、誤差を記録する。
   配位の生成(Monte Carlo)がまだないので、この強さの確認はまだない。

検証できないもの:arity や次数についての全称的な主張(帰納法が必要)と、弱同値。
強さ 5、6 は、与えた範囲の外については証明にならない。

### 4.2 独立性の等級(論文との照合)

Wolfram Language の実装と Python の参照実装は、同じ読み手(Claude)が同じ論文を読んで書く。
読み違いは両方に入りうるので、2 つの実装の一致は、論文の読み方の確認にはならない。
そこで、論文と照合する確認には、強さとは別に独立性の等級をつける。

- **A**:論文の式とは別の原理から出る確認。ゲージ不変性、整数性、双対性、圏の側の量(Gauss–Milgram の和、spin、braiding)、
  その論文を読む前にここで導いていた恒等式、別の定義の量との一致。
- **B**:論文の式を実装し、論文の式・数値・図を再現する確認。読み違いは検出できない。
- **C**:数値から読み取ったもの(当てはめ、重みつき平均の形など)。導出はない。

主な主張のそれぞれに、A の確認を少なくとも 1 つつけることを目標にする。B と C だけの主張は、そう書く。
等級は、論文の主張の確かさではなく、この確認がこちらの読み違いをどこまで検出できるかを表す。

### 4.3 記録の形式

- 論文と照合する確認は、4.4 の表に 1 行ずつ書く:主張、出典(arXiv 番号と式番号)、TestID、強さ、独立性、根拠と成り立つ条件と残り。
  強さ 5 には、厳密な計算か、浮動小数点の許容誤差かを添える。
- テストの直前のコメントには、これまでどおり、出典の式番号と参照実装の名前を書く。
- 予想を先に書く:照合を走らせる前に、論文から読んだ予想値を、式番号つきで参照実装とテストに書く。数値を見てから予想を合わせない。
- 食い違いは `docs/DISCREPANCIES.md` に記録し、誤植、暗黙の条件、規約の違い、こちらの読み違い、誤りのどれかに分類する。
  「誤り」に分類するのは、作者に確かめた後だけである。
- 書き方:「定式化が正しいことを示した」とは書かない。「次の性質を、次の格子・配位で、次の強さと独立性で確かめた」と書く。
- 著者による確認(2026-12-23):ここで導いた式のうち、チュートリアル論文に式や図として入れたもの(framing の重み、cup 積を層で変えたときの鎖の解・profile・ゆっくりの極限、Z₂ monopole の十分条件、バンド模型の mesh の条件、(49) の数値積分)は、著者が確認済みとした。3.9 節の各項目にある「利用者による確認はまだ」は、その項目を書いた時点の記録として残してあり、項目ごとには直していない。論文に式を入れていない導出は、この確認に含まれない。文献の図の読み方を、その文献の著者に確かめていないことは、変わらない。

### 4.4 照合の記録:U(1) の格子 Chern–Simons–Maxwell 理論

出典の式番号は、断らないかぎり arXiv:2410.11034(Xu–Chen)のもの。内容は 3.9 節にある。
同論文を初めて扱ったのは v0.38.0 で、それより前の版で導いていたものは、その版を書いた。

| 主張 | 出典 | TestID | 強さ | 独立性 | 根拠、成り立つ条件、残り |
|---|---|---|---|---|---|
| 作用と、1-form ℤ のゲージ変換での変化 | (2.6)、(2.8)、(2.9) | `Villain-xu-chen-action` | 3(3 次元) | A | (2.9) の多項式が、v0.18.0 で arXiv:2303.06160 の形式から導いていた q(m, n)(`ChernSimonsLargeGaugeAnomaly`)から ∪₁ の項を除いたものに等しい。同論文は δn = 0 を課すので、∪₁ の項は現れない |
| 余分な零モード(`q_x + q_y + q_τ = π`。辺がすべて奇数ならない) | 脚注 13 | `Villain-Chern-Simons-zero-modes` | 5(厳密。5 つの格子) | A | v0.15.0 で、arXiv:2303.06160 に対して行列の階数から数えていた |
| Reidemeister torsion R = 1(T³) | (5.12) | `Villain-reidemeister-torsion` | 5(厳密。2×2×2、2×2×3、3×4×5 ほか) | A | R の定義は論文から読んだ。値は、行列式の直接の計算と、行列木定理から出る式 `(Vτ)^binom(d−1, k)` の 2 通りで 1 になる。一般の格子での証明ではない |
| bulk のスペクトル(Euclid 版)と、分配関数の閉じた式 | (3.6)、(3.7)、(5.13)〜(5.15) | `Villain-chern-simons-maxwell-bulk` | 5(浮動小数点。3×4×5 ほか、10⁻⁹〜10⁻¹²) | A(式の形) | 作用から作った核の行列式と、閉じた式が一致する。規格化は両方で同じ導出を使うので、\|k\| の因子の独立な確認ではない。(3.7) の ω の符号は `docs/DISCREPANCIES.md` の 1。Lorentz 符号と c ≠ 1 は未 |
| 基底状態の縮退 \|k\|(偶数・奇数の level) | 5 節、(5.10)、(2.10)、(2.11) | `Villain-chern-simons-maxwell`、`Villain-chern-simons-maxwell-odd` | 5(浮動小数点。空間 3×3 と 4×4、L ≤ 32、10⁻³〜10⁻⁹) | B | k ≠ 0 の規格化は導出によるもので、独立な数え上げはしていない。A にするには、圏の側の線の数(偶数 level で k 本)との比較をテストに足す。奇数 level は線が 2k 本なので、縮退 \|k\| との対応を別に書く必要がある |
| カイラルなエッジのモード | 4 節、(6.20)〜(6.22) | `Villain-chern-simons-maxwell-edge` | 5(浮動小数点、10⁻¹²) | B | モードの形と境界条件は論文から読んだ。半空間の位置空間での運動方程式と、c ≠ 1 は未 |
| 重力アノマリー `2π sgn(k) δx/(24L)` | 6.2 節、(6.23)〜(6.31) | `Villain-chern-simons-maxwell-edge-phase` | 5(浮動小数点。境界 64 site、10⁻¹⁰〜10⁻¹²) | B | (6.23) の位相を実装し、同論文の手順(2 つの温度の差)で普遍的な項を取り出した。半空間でどの実の q_y が現れるか、(6.24) の符号 `(−1)^{n₀(L−1)δx}`、c ≠ 1 は未 |
| bulk の零点の対は、2 つの温度の比較に効かない | 6.2 節の前提 | `Villain-chern-simons-maxwell-bulk-root` | 5(浮動小数点、10⁻¹⁰〜10⁻¹²) | A | 対の位相が厳密に q_xδx であることを、ここで導いて確かめた |
| Wilson loop の相互統計 `2π/k ×(絡み数)` | 7.1 節 | `Villain-chern-simons-maxwell-wilson` | 5(浮動小数点。20³、2×10⁻³) | A | 期待する値は圏の側の braiding。条件:loop どうしの距離が相関長 2πβ/k より十分大きく、β/k が 0.1 の付近であること。条件の外では位相的な値にならない |
| 線の spin 1/(2k) | 7 節 | `Villain-chern-simons-maxwell-spin`、`Villain-displaced-linking-number` | 5(浮動小数点。28³、β/k = 0.1、10⁻⁴) | A | 期待する値は圏の側の spin。条件:自己絡み数がずらす向きによらない曲線で、どの部分も格子間隔の数倍あること |
| 2 つの framing の間の補間 | 7.1 節 | `Villain-chern-simons-maxwell-spin`、`Villain-chern-simons-maxwell-cup-convention` | 5(浮動小数点) | C | 「重みつき平均」の形は数値から読んだもので、導出はない。重みの値は、象限の磁束として測ったものと 3 桁で合う(v0.69.0。`Villain-chern-simons-maxwell-quadrants`)。v0.70.0 の訂正:形は同論文の (7.7) にあり、重みの式は下の「framing の重みの式」の行 |
| cup 積の規約を変える(一様な場合) | 7.2 節の一部 | `Villain-chern-simons-maxwell-cup-convention` | 5(浮動小数点。12³ と 28³) | A | σ と −σ が同じ値になることと、鏡映で複素共役になることを確かめた。場所ごとに変える構成(Fig. 21)は未 |
| Gauss–Milgram の和(偶数 level で `√k e^{2πi/8}`、奇数 level で 0) | arXiv:2601.04318 の (2) | `EnCategories-Gauss-Milgram` | 5(level 1〜12 のうち 9 つ。10⁻¹²) | A | 圏の側だけの確認である。格子の側の T の期待値と、位相の符号の規約は未 |
| framing アノマリー +2π/24 | arXiv:2601.04318 | なし | | | 未 |
| 奇数 level の符号 `z_χ[s]` | arXiv:1902.06756 の (82)、(83)。arXiv:2106.05274 の (51)、(52) | `Villain-chen-fermion-sign`、`Villain-chen-tata-grassmann`、`Villain-Gu-Wen-sign` | 5(厳密。3×3×3 から 4×4×4 の 3 つの格子の 16 個ずつ) | A | v0.22.0 で条件から探して作った順(`GuWenGrassmannSign`)、Chen–Tata の式、Chen の式の 3 つが、関数として一致する。d = 3 だけ。d が偶数の場合、∪ᵢ の規約の項ごとの対応、spin 構造ごとの違いが現れる量は未 |
| 場所ごとに cup 積を変える中間の層 | 7.2 節、Fig. 21 | `Lattice-interpolated-cup`、`Lattice-interpolated-cup-action` | 3(一般の χ と cochain、記号的な基点。3 次元、一部 4 次元)と 5(4³ の作用、整数) | A(層の規則を、2 つの規約の間のホモトピーから先に作り、後で図と比べた) | 「層の規則を選べば Leibniz 則が保たれる」は成り立つ。ここでの規則は、Fig. 21b と層の上の局所項 `Σ (dA)_{xτ}(dA)_{xy}` だけ違う(どちらもゲージ不変)。Fig. 21b の対は図から読み、符号はゲージ不変性から決めた(81 通りのうち 1 通り。著者には確かめていない)。磁束と Wilson loop は次の行 |
| 場所ごとに cup 積を変えたときの磁束と Wilson loop | 7.2 節、Fig. 22 | (テストはない。`reference/cslayer_reference.py`) | 5(12×12×16 と 12×12×24。大きい格子は探索用のプログラムで、レポジトリにない) | B(profile の前後の形の再現)。A(磁束の保存から決まる差 x − y) | profile は、層の下で対角、上で反対角(同論文のとおり)。層をまたぐ長方形の位相の差 x − y は層の規則に依らず、和は依る。4 回の変更の後の位相は、枠の 1 回のねじれの値にならない。同論文は位相を述べていないので、食い違いとしては扱わない。著者には確かめていない。v0.70.0 の訂正:1 回のねじれにあたる値は ±2e ではなく ±2(下の「(7.7) の言葉で」の行) |
| 場所ごとに cup 積を変えたとき、決まっている量と決まっていない量 | 7.1、7.2 節 | `Lattice-cup-homotopy-field-strength`、`Villain-chern-simons-maxwell-quadrants` | 3(場の強さの項としての書き直し。記号的な基点、8 つの規約と 3 つの方向)と 5(象限の磁束。24×24×4、β/k = 0.1。参照実装と 10⁻⁸、v0.46.0 の曲線の値と 10⁻³) | A(x − y を、層のない理論の象限の磁束から求めて比べた。4〜5 桁。v0.46.0 の重みを、別の量である磁束と比べた。β/k ≤ 0.1 で 3 桁)。C(質量が小さいときの u) | cup 積を領域の中で変えることは、領域の中に場の強さの項 `χ H(dA, dA)` を足すことである。差 x − y は cup 積が 1 つの理論で決まり、和は決まらない。質量が小さいと和は差に比べて小さくなる(数値から読んだ形で、導出はない)。層をまたぐ Gauss 積分は参照実装だけで、Wolfram Language の関数とテストはない。著者には確かめていない |
| 層をまたぐ位相を (7.7) の言葉で(絡み数の変化 1 にあたる値との比較) | 7.2 節、(7.7)、Fig. 18(b) | (テストはない。`reference/cstwist_reference.py`) | 5(24×24×32 から 32×32×64。標準ライブラリの解法。48×48×96 でも 3 桁まで同じ) | A(すべての管が 4 分の 1 回るときの値 ±1 を先に求めて比べた)。C(β/k への依り方) | 層 1 つの x + y は β/k が小さくなると大きくなり、1 で止まらない。β/k = 1/64(Fig. 18(b))で、Fig. 21b の読みの規則は 0.96、ホモトピーの規則は 1.41。v0.68.0 の「±2e が 1 回のねじれ」は訂正(同論文の値は ±2)。食い違いとしては扱わない。著者には確かめていない |
| 層をまたぐ磁束の通り道(磁束の並び、距離 r の成分にかかる時間、半平面を横切る磁束) | 7.2 節、Fig. 18(b)、Fig. 22 | (テストはない。`reference/csflow_reference.py`、`reference/cstwist_reference.py`) | 5(浮動小数点。24×24×32 と 32×32×64。β/k < 1/64 の値は 64×64×128 まで) | B(磁束の並びと、時間が r に比例することの再現)。A(位相が半平面を横切る磁束の 2 倍であることを先に書き、場と位相の 2 つの計算で比べた。4 桁) | 腕の入れ替わりと、かかる時間が r に比例することは、同論文の記述と合う。半平面を横切る磁束(位相)は、管が剛体として回るときの値 −1 にならず、符号も逆。大部分は line のすぐ隣で横切る。Fig. 21b の読みの規則も、β/k < 1/64 で 1 を超える(1/80 で 1.25)。著者には確かめていない |
| cup 積をゆっくり変えたときの位相(層の規則に依らない値) | 7.2 節 | (テストはない。`reference/csramp_reference.py`) | 5(浮動小数点。16×16×40 と 20×20×48。表の値は 32×32×64 と 32×32×96) | A(2 つの規則が同じ値に近づくことを先に予想して比べた)。C(その値の β/k への依り方) | T 層かけて変えると、2 つの規則の x + y の差は 1/T² で小さくなる。共通の値は、β/k = 0.1、0.05、0.03、0.02 で 0.160、0.52、1.14、2.00。1 でも e でもない。値の式は次の行(v0.73.0)。著者には確かめていない |
| ゆっくり変えたときの位相の式(χ が一定の理論の応答から) | 7.2 節 | (テストはない。`reference/csadiabatic_reference.py`) | 5(浮動小数点。16×16 と 20×20、幅 6 と 8。∂_ω は中心差分、χ の積分は 12 点。表の値は、同じ計算の numpy 版で 64×64 から 128×128) | A(式を先に導き、T 層かけた Gauss 積分の値と比べた。x と y のそれぞれが 10⁻⁴。上げ方の形に依らないことも、先に予想して比べた)。C(m が大きいときと小さいときの振る舞い) | x + y = (k/π)∫(Φ_x + Φ_y)dχ。端の寄与は対称性で落ちる。層の規則にも上げ方にも依らないが、整数ではなく、β/k に依る(1/64 で 2.745、1/125 で 6.109)。導出は Claude。著者には確かめていない |
| ゆっくり変えたときの位相の閉じた形(静的な磁束の重なり) | 7.2 節、(7.7) | `Villain-chern-simons-maxwell-slow-change-rate`、`Villain-chern-simons-maxwell-slow-change-overlap` | 5(浮動小数点。運動量 1 つずつで 10⁻⁸、格子の和で 10⁻¹¹、場からの計算と 10⁻⁹。Wolfram Language と参照実装は 10⁻¹⁰。2 つの極限の係数は解析的) | A(閉じた形と、極限の係数 1/(4π)、1/(2√2) を先に導いて数値と比べた。Gauss 積分の場だけからの計算と、(7.7) の重みの関数という、別の 2 つの道とも一致)。C(定数 −1) | x + y = ∫dχ Σ_p b_χ(p)²(b は静的な line の磁束)。小さい m で m²/(4π)、大きい m で m/(2√2) − 1。一周では 2(x + y)。Σ b² = 1 のときだけ、絡み数にあたる値になる。導出は Claude。著者には確かめていない |
| 層 1 つの変更の厳密な解(磁束の鎖) | 7.2 節、Fig. 21 | `Villain-chern-simons-maxwell-layer-phases`、`Villain-chern-simons-maxwell-layer-position` | 5(浮動小数点。漸化式は Gauss 積分の場と 10⁻¹⁵、step のまわりの磁束 3×10⁻⁸、位相は x と y のそれぞれが Gauss 積分と 10⁻⁷(16×16×40)。Wolfram Language では、位置空間の Gauss 積分(4×4×16)と 4×10⁻⁴) | A(運動方程式と解を先に書いて、Gauss 積分の場と位相に比べた。大きい m の係数 0.136688 も先に導いた)。C(小さい m の極限、定数、F′ の係数) | 層の規則の違いは、鎖の 1 か所の項の違い。x − y = e は規則に依らない。x + y は、小さい m で 2 つの規則ともゆっくりの極限に近づき、大きい m で同じ係数 0.136688 m(ゆっくりの極限は 0.3536 m)。F′ は Fig. 21b の読みで、著者には確かめていない |
| 何層かかけて変える場合の厳密な解(3 重対角) | 7.2 節 | `Villain-chern-simons-maxwell-profile-phases`、`Villain-chern-simons-maxwell-profile-position` | 5(浮動小数点。χ の変わる slice の磁束は Gauss 積分の場と 2×10⁻⁷、位相は x と y のそれぞれが Gauss 積分と 3×10⁻⁸(16×16×40、T = 1、2、4)。Wolfram Language では、位置空間の Gauss 積分(4×4×16)と 7×10⁻⁴) | A(式を先に書いて、Gauss 積分の場と位相に比べた。x − y が profile に依らないこと、1/T² で近づくことも先に書いた)。C(大きい m:係数 c₁ は予想のとおりだが、残りが有界という予想と、尺度が m² という予想は外れた。T/m の関数、0.0127 m³/T²、√m は数値) | 規則 F だけ。x + y は T について単調で、大きい m では (x + y)/(ゆっくり変える値) が T/m の関数。磁束が静的な値に追いつく前に、位相はゆっくり変える値になる |
| 規約の一周(4 回の変更)の厳密な解 | 7.2 節、Fig. 22 | `Villain-chern-simons-maxwell-cycle-phases`、`Villain-chern-simons-maxwell-cycle-position` | 5(浮動小数点。一周のすべての slice の磁束が Gauss 積分の場と 10⁻¹³、位相は X と Y のそれぞれが Gauss 積分と 10⁻⁹(16×16×40、16×16×48)。Wolfram Language では、位置空間の Gauss 積分(4×4×20)と 3×10⁻⁵) | A(漸化式の項の形と符号、X = Y、大きい m の係数 1/5 を先に書いて、Gauss 積分の場と位相、数値に比べた。小さい m の m²/π は推測として先に書いた)。C(一周の位相の表、定数、間の層/m の関数) | 4 つのホモトピーの項の和は (dA)_xy²。一周の位相 X は β/k と変更の並べ方に依る数(続く 4 つの slice で、β/k = 1/64 のとき 1.95、1/80 のとき 2.35。絡み数 1 にあたる値は、大きさが 2。符号は次の行)。食い違いとしては扱わない。著者には確かめていない |
| 一周の向きと、正味の磁束の向き | 7.2 節、Fig. 22 | `Villain-chern-simons-maxwell-cycle-sense` | 5(浮動小数点。逆回りの一周の位相は、鏡映の関係と 10⁻¹³、Gauss 積分と 10⁻⁹。半平面を横切る磁束は −X/2 と 10⁻⁵(24×24、β/k = 0.1、1/64)) | A(逆回りの関係と c = −X/2 を先に書いて、Gauss 積分の場に比べた) | X は正で、正味の磁束はずれと逆向きに line を回る(続く 4 つの slice で、1/64 のとき 0.98 周)。管がずれについて 1 周すれば X = −2。同論文が絡み数の符号と値をどう数えたかは分からない。食い違いとしては扱わない。著者には確かめていない |
| ゆっくり変える極限の、大きい m での定数 −1 | 7.2 節 | `Villain-chern-simons-maxwell-slow-change-phases` | 5(浮動小数点。χ の積分の閉じた形は、数値積分と 10⁻¹³。展開は m = 3200 まで(m ×(残り + 1) = 1.50000)。定数は解析的。Wolfram Language と参照実装は 10⁻¹⁰、鎖の関数の外挿と 3×10⁻⁵) | A(定数の導出を先に書いて、数値と比べた。ただし値 −1 は v0.74.0 から知っていた)。磁束の動きの推測は外れた | x + y = m/(2√2) − 1 + 3/(2m)(3/2 は数値)。−1 は運動量 (0, π)、(π, 0) から。管がずれについて回る値と同じ数だが、ゆっくり変えても磁束は剛体の管のようには回らない(β/k = 1/64、T ≤ 16)。導出は Claude。食い違いとしては扱わない。著者には確かめていない |
| 半平面を横切る磁束(距離ごと。鎖の解から) | 7.2 節、Fig. 22 | `Villain-chern-simons-maxwell-half-plane-flux` | 5(浮動小数点。位相との関係は厳密(10⁻¹⁶)。Gauss 積分の場と 4×10⁻⁴(24×24×96)、32×32 の数値と 3 桁。ゆっくりの極限は 1/T² で近づく) | A(式を、符号も含めて先に書いて、場と比べた。ゆっくりの極限の形も先に書いた)。距離が大きいときの比の推測は外れた | c_E(d)、c_N(d) は運動量の和。ゆっくりの極限は閉じた形。どの速さでも、離れた管は磁束の一部しか運ばず(比は 1 にならない)、正味の磁束は line の隣を、ずれと逆向きに横切る。規則 F だけ。導出は Claude。著者には確かめていない |
| 場所に依る cup 積の Gauss 積分(位置空間。積そのものから核を作る) | 7.2 節 | `Villain-chern-simons-maxwell-kernel`、`Villain-chern-simons-maxwell-position-space` | 5(整数で厳密:3×3×4。浮動小数点:4×4×6 と 4×4×8、10⁻⁹) | A(cup 積が 1 つの場合と、χ が τ だけに依る場合:運動量空間の別の実装と一致)。C(χ が 3 つの座標に依る場合:同じ解き方の 2 つの実装の一致だけ) | cup 積の定義から核を作るので、式の写し間違いが入らない。ゲージ不変性と `χ H(dA, dA)` の恒等式は、χ が x、y にも依る場合も整数で成り立つ。小さい格子用 |
| framing の重みの式((7.7) の重みを閉じた形で) | 7.1 節、(7.6)、(7.7) | `Villain-chern-simons-maxwell-framing-identity`、`Villain-chern-simons-maxwell-framing-weights` | 5(浮動小数点。4×4×6 の格子で、恒等式の両辺が 10⁻¹⁰。24³、β/k = 0.1 で、octant ごとの和が参照実装と 10⁻⁹) | A(Gauss 積分と、導いた重みでの絡み数の和という、別の 2 つの量の一致。重みの値は、v0.69.0 の e から先に予想して比べた。6 桁) | 位相は、ずらした曲線との絡み数の、重み wt(u) つきの和に厳密に等しい。重みは m² × (1/G の Fourier 変換) の、2 つのずれについての平均。octant ごとの和への置き換えは、曲線の各部分が重みの届く範囲より長いときだけ。導出は Claude によるもので、利用者の確認はまだ |
| Lorentz 符号と c ≠ 1 | 2、3 節 | なし | | | 未 |

### 4.5 照合の記録:有限の中心による拡大

出典の式番号は、断らないかぎり arXiv:2412.18796(Shiozaki–Chen)のもの。内容は 3.9 節の最後の小節にある。

| 主張 | 出典 | TestID | 強さ | 独立性 | 根拠、成り立つ条件、残り |
|---|---|---|---|---|---|
| 持ち上げ u(w) | (6)〜(12) | `NonAbelian-stiefel-whitney-flux` | 5(浮動小数点、10⁻¹⁰〜10⁻¹²) | A(w の上にあることと trace の符号) | 対数を使わずに作っている。同論文の指数関数との一致は、可換な面の中の回転についてだけ確かめた。それと `u(wᵀ) = u(w)†`((11)、(12))は参照実装(r = 2〜6)にあり、直接のテストはない(z が頂点の順序に依らないことは下の行) |
| ゲージ変換で z は coboundary だけ変わり、閉じた面の上の和は変わらない | (16)〜(20) | `NonAbelian-so3-center-flux`、`NonAbelian-sun-center-flux`、`NonAbelian-stiefel-whitney-flux` | 5(4×4 と 5×4 の決めた場) | A | ゲージ不変性。テストは和(mod 2、mod 3)を見る。η による式 (19) は参照実装(SO(3)、6×6) |
| link の持ち上げの取り方に依らない | II.B 節 | `NonAbelian-whitney-sum` | 5(4×4 の決めた場と 2 本の link。乱数の符号は参照実装) | A | 持ち上げに符号 (−1)^η を掛けると、z は δη だけ変わる(mod 2 の厳密な等式) |
| 立方格子の式と単体の式 | (13)〜(15)、(24)、(25) | `NonAbelian-simplex-plaquette` | 5(2×2 の決めた場の 4 面。4×4 と 3³ の 291 面は参照実装) | B | 面を対角線で切り、対角線に 2 本の link の持ち上げの積(またはその −1 倍)を置くと、`z_□ = z_013 + z_023`(mod 2 の厳密な等式で、符号に依らない)。同じ持ち上げから作った 2 つの関数の比較であって、対角線に別の変数を置いた三角形分割との比較ではない |
| z は branching structure に依らない | (11)、(12) | `NonAbelian-simplex-flux` | 5(5 頂点の決めた場と、頂点の順序 1 つ。120 通りの順序と乱数の場は参照実装) | A(頂点の順序を変えた複体の上の計算との一致) | `u(wᵀ) = u(w)⁻¹` による。向きが逆になった辺には転置を置く |
| 直和の持ち上げは branching structure に依る | 脚注 7 | `NonAbelian-simplex-flux` | 5(同じ場と順序。120 通りは参照実装) | B(脚注の式の再現)。変化の式は A | `ũ(wᵀ) = (−1)^{s s′} ũ(w)⁻¹`。z̃ の変化が、向きが逆になった辺の上の s s′ の和であることは、ここで導いた |
| Whitney の和(単体の上) | (22)、(23) | `NonAbelian-simplex-flux` | 5(5 頂点の決めた場、三角形 10 個。乱数の場は参照実装) | B(式の再現)。順序の差は A | 立方格子の行と同じ。複体は 1 つの 4 単体で、類は自明。閉じた面の上の例は次の行 |
| s、z の類は w₁、w₂(閉じた面の上の直線束の和) | II.B〜II.D 節、(2) | `NonAbelian-surface-rp2`、`NonAbelian-surface-torus` | 5(RP² と T² の決めた束 11 個。乱数の 320 個の場は参照実装) | A(期待する値は直線束の和の位相から。RP² で a∪a ≠ 0) | holonomy は 1。RP² の L⊕L は w₁ = 0、w₂ ≠ 0 で、トーラス(周期的な格子)にはない例。z の和の式そのものは、cochain の段階の行とゲージ変換の行から出る。直線束の和に分かれない束は次の行 |
| s、z の類は w₁、w₂(直線束の和に分かれない束) | II.A 節、III 節の作り方 | `NonAbelian-projector-sphere`、`NonAbelian-projector-projective-plane` | 5(正二十面体と、その対蹠点での商。四面体、八面体、細分した 42 頂点と 21 頂点は参照実装) | A(期待する値は位相から。S² の Euler 数 2、スピン 1/2 の束の Chern 数 1、RP² で w(E) = 1 + a + a²、E ⊕ L が自明。Chern 数は、持ち上げを使わない U(1) の link から) | 射影の像の frame から link を作る。S² の接束は w₂ = 0 で、自明でないことは向きづけた場の n の和(±2)に出る。接束は、四面体では s が閉じず、八面体では link が作れない。同論文にこれらの例はない |
| link は測地線に沿った平行移動、Θ は三角形の立体角(S² の接束とスピン 1/2 の束) | (4)、II.B 節(holonomy が 1 に近いという仮定) | `NonAbelian-geodesic-transport`、`NonAbelian-geodesic-area` | 5(4 点と、頂点を動かした正二十面体。乱数の点の凸包 410 個は参照実装)。凸包の数え上げは 6 | A(立体角と平行移動は、link を使わない式から) | この作り方で接束の正しい値が出る条件は「すべての辺で θ < π/2」。スピン 1/2 の束は、凸包ならどれでも写像度のとおり。一般の束と、バンド模型の mesh の条件は未 |
| mesh の細かさ(模型 (27)、(29)〜(31)) | III 節(mesh の大きさは書かれていない) | `NonAbelian-band-mesh` | 5(L = 5、6、7 と決めた m。L = 3〜12 と m の 600 個の値は参照実装) | A(C_L は U(1) の link から、ν は z から。変わる場所は式から) | L が奇数のとき、−2 < m < −2cos(π/L) で ν が違う。L が偶数(4 以上)なら、gap のあるすべての m で正しい。十分条件(面の像が開いた半球に入る)は 2 バンドの場合だけ。式はここで導いたもので、文献との照合は未 |
| 格子の Chern 数(Fukui–Hatsugai–Suzuki)との照合 | FHS1(arXiv:cond-mat/0503172)の (7)〜(16)、FHS2(arXiv:cond-mat/0507466)の数値。同論文の IV 節は FHS1 に帰着すると述べる | `Villain-band-chern-number`、`NonAbelian-band-shifted-mesh` | 5(2 バンドの模型の L = 5、6、FHS の Hamiltonian の 3×9 と 15×45 の mesh。N_B = 3〜11 と、ずらした mesh は参照実装) | B(2 編の数値の再現)。ずらした mesh と臨界点での予想は A | 2 編の mesh は gap の閉じる運動量を含み、転移の場所はずれない。含まない mesh ではずれる(2 編にない)。`VillainFromLinks` の flux が −n₁₂。実の frame では (16) の link は (−1)^s |
| SO(2) では z = n mod 2、w₂ = c₁ mod 2(単体の上) | IV 節の類比 | `NonAbelian-surface-torus` | 5(c = 1、2 の決めた場。乱数の 1800 個の場は参照実装) | A(n と c は角度と向きから計算し、持ち上げを使わない) | 三角形ごとの等式。四面体の境界では、Z₂ monopole が U(1) の monopole の偶奇になる |
| z の和は、holonomy が固有値 −1 を通らないかぎり変わらない | II.B 節(holonomy が 1 に近いという仮定) | なし(参照実装だけ) | 5(20 本の道) | A | 和が変わった 37 歩のすべてで、Θ が π の 0.995 倍以上の三角形がある |
| 1 つの軸のまわりの回転では z = n mod 2 | IV 節の類比 | `NonAbelian-so3-center-flux`(一様な flux の和) | 5 | A | Villain の層の整数 n との一致。面ごとの一致は参照実装(6×6、4³) |
| N = 2 で、PSU(N) の z と SO(3) の z が一致する | — | `NonAbelian-sun-center-flux` | 5(4×4) | A | 2 つの別々の持ち上げ(trace の扇形と、四元数)の一致 |
| Whitney の和(コホモロジーの段階) | (2) | `NonAbelian-stiefel-whitney-flux` | 5(4×4。鏡映を含むゲージ変換の後) | A | 期待する値 n₁n₂ mod 2 は、直線束の和の位相から出る。cochain の段階は次の行 |
| Whitney の和(cochain の段階)と、直和の順序 | (21)〜(23)、脚注 7 | `NonAbelian-whitney-sum` | 5(4×4 と 3³ の決めた場。面ごとの mod 2 の等式。乱数の場 339 面は参照実装) | B(式の再現)。順序の差は A | `z̃ = z + z′ + s′∪s` は、同論文の導出を立方格子に移したもの(持ち上げ ũ の読み方は論文による)。2 つの順の差が δ(s∪₁s′) であることは、(21) と Lattice の層の ∪₁ から出る別の確認。単体の上の式は下の行 |
| 十分に細かければ δz = 0 | II.D 節 | `NonAbelian-center-monopoles`、`NonAbelian-plaquette-angle` | 5(3³ と 5×4 の決めた場。乱数の場と探索は参照実装) | A | 同論文は条件を書いていない。十分条件 `tr W > r − 1` をここで導いた(三角不等式)。著者による導出の確認と、文献との照合は未。四面体では、同じ議論で `tr W > r − 2`(参照実装の乱数の場だけ) |
| W₃ の cochain δZ/2 が整数 | II.D 節 | `NonAbelian-bockstein` | 5(厳密な整数の例と、3³ の場) | A | 整数であることは δz = 0 の言い換えである。周期的な格子では類はいつも自明で、自明でない例は未 |
| band 模型の数値 | (27)〜(31) | `NonAbelian-band-model`、`NonAbelian-band-whitney` | 5(6×6 と 4×4 の mesh。16 個の m と L = 4、6、8、12、16 個の (m_x, m_y) は参照実装) | B((28)、(31) の値の再現)。Chern 数との一致と s の和は A | frame は trial vectors で固定している(固有ベクトルの選び方に依らない)。(27) の ν は、2 バンドの模型の Chern 数 mod 2 に等しい(U(1) の link で計算。参照実装)。L = 3 では (28) と違う m がある(同論文は mesh の大きさを書いていない)。摂動つきの 8×8 の模型は、同論文の摂動と同じものではない |
| SVD による正規化が鞍点であること | (4)、IV 節 | `NonAbelian-band-frames` | 5(1 つの link。乱数の 178 個の行列は参照実装) | A(O(r) のほかの元との比較) | `w = U Vᵀ` は `tr(wᵀ w̃)` の O(r) の上の最大で、`wᵀ w̃` は対称で正。IV 節の重み (32) そのものは計算していない |

### 4.6 照合の記録:SU(2) の場の内挿と、Chern–Simons 位相の鞍点

出典の式番号は、断らない限り arXiv:2411.07195(Zhang–Chen。読んだのは第 4 版)のもの。内容は 3.9 節の最後の 18 の小節にある。

| 主張 | 出典 | TestID | 強さ | 独立性 | 根拠、成り立つ条件、残り |
|---|---|---|---|---|---|
| 面の中への内挿 g₊、g₋ の端の値と、ゲージ変換での共役 | (21)、(23)、(24)、(26) | `NonAbelian-su2-plaquette-interpolation` | 5(1 組の u、k̂、w。10⁻¹²。乱数の 200 組は参照実装) | A(同論文が求める性質を、実装した式で確かめた) | u = −1 での g₊ と、u = 1 での g₋(y > 1/2)には結果がない |
| g̃_x が g₋(k̂ = t̂)と g₊ をつなぐ | (41)、(42) | 同上 | 5 | A | |
| r̂ の端の値と回転 | (36)〜(38) | 同上 | 5 | A | r̂(y) は大円の弧の上にあり、y = 1/2 で中点(ここで導いた)。角度は y に比例しない(2 rad で、y = 1/4 のとき全体の 0.2137。同論文も比例するとは書いていない) |
| 立方体の中への内挿 h の 4 通りの、端の値、底、上、共役 | (28)〜(35)、(39)、(43) | `NonAbelian-su2-cube-interpolation` | 5(2⁴ の決めた場の 2 つの立方体、4 通りの ξ の組。10⁻¹⁰。3 つめの立方体は参照実装) | A | 側面に ξ = ± の両方がある場。y_c = 1/2 での連続性は、2×10⁻⁹ 離れた 2 点の差で見た |
| 線 R の端の値とゲージ変換 | (45)、(46)、(52) | `NonAbelian-su2-interpolated-lines` | 5(2 つの立方体) | A | |
| T が立方体の境界の上で連続(12 本の辺で、2 つの面の式が一致) | (47)、(48) | 同上 | 5(2 つの超立方体、辺ごとに 5 点。10⁻¹⁰) | A(同論文は「確かめられる」と述べている) | 図の頂点の番号と loop の向きの読み方に依る(著者には確かめていない)。面の内部の連続性は、式の形から |
| T のゲージ変換 | (52) から | 同上 | 5 | A | (49) のゲージ不変性の前提になる(下の行) |
| 可換な場(面の角度が一定)で W = 0、P → (f₁₂f₃₄ − f₁₃f₂₄ + f₁₄f₂₃)/π | (49)。極限の式は、ここで手で導いた | `NonAbelian-su2-saddle-abelian` | 5(1 つの超立方体。size = 8 で差 2.3×10⁻⁶、16 でその 3.9 分の 1 より小さい。size = 2〜32 は参照実装) | A(連続の (1/4π²) f∧f から、(49) とは別に導いた値) | 符号は方向の順だけで決まるので、積の順の読み違えは、これでは見えない |
| W と P のそれぞれのゲージ不変性 | (52) から | `NonAbelian-su2-saddle-terms` | 5(2 つの場。size を固定して 10⁻¹⁰) | A | 離散化がゲージ変換と両立していることによる。積分の正しさは、これでは分からない |
| W が基点の取り方に依らない(size → ∞ で) | (51) の後の記述に対応 | なし(参照実装) | 5(1 つの場。size = 8、16、32 で差が 1/size²) | A | 対角化の式 (51) は実装していない。W は S³ の上の体積として計算した |
| 閉じた格子での和が 0 mod 2π | (53) | `NonAbelian-su2-saddle-terms`(size = 4 での和の値を固定するだけ。収束は参照実装) | 5(2⁴。面がすべて ξ = +、link の角度が 1.0 までと 1.6 までの 2 つの場。size = 8〜64 で 1/size²) | A(W の和と P の和は、それぞれ 1 の程度で、打ち消す) | ξ = − の面のある場と、粗い場は、次の行 |
| 同上。ξ = − の面のある場、粗い場 | (53) | `NonAbelian-su2-saddle-extrapolation`(滑らかな場の、4 区間からの和の値を固定するだけ。収束は参照実装の `long`) | 5(2⁴ の 6 つの場。場に合わせた格子の 32 区間と、その細分からの外挿で、和は 0.011 以内。遅い 2 つは、64 区間から 0.0012 以内) | A(第 2 の方法の式 (24)、(34)〜(44) の読み方を、式そのものではない性質で確かめた) | 等間隔の格子では読み取れなかった(128 区間で +0.034、+0.055)。外挿は、2 つの格子の値が近いときだけ意味を持つ(16 区間からは、0.22 外れる場がある)。ξ = − の面の置き方は 2 通りだけ |
| 場に合わせた格子がゲージ変換で変わらない。可換な場(面の角度が一定)では等間隔のまま | (ここで決めた手続き) | `NonAbelian-su2-saddle-grid` | 5(10⁻¹⁰、10⁻¹²) | A | 式との照合ではなく、手続きの性質 |
| 格子の細分で誤差が 4 分の 1 になり、外挿が可換な場の式に合う | (49)。極限の式は v0.82.0 | `NonAbelian-su2-saddle-extrapolation` | 5(可換な場の 1 つの超立方体。4 区間と 8 区間からの外挿で 10⁻⁸。参照実装では、8 と 16 から 9×10⁻¹¹) | A | 1 つの場だけ。ξ = − の面のある場での比は、参照実装で 5.6、4.3 |
| 連続極限で (1/4π)∫tr(F∧F) になる。−A の値にはならない | (49)、(1)、付録 A | なし(参照実装) | 5(1 つの滑らかな場の 1 つの超立方体。辺 0.1、0.05、0.025 で比 1.114、1.051、1.024) | A(連続の量との比較。積を逆の順に読むと −A の値になるので、読み方を区別する) | 1 との差は辺に比例する(予想は 2 乗)。「逆の順に読む = link の転置と W の符号の反転」は、ここでの議論 |
| 一定の可換な磁束で、鞍点での電荷が 2nn′ | (7)、(8)、(49)。連続の (1/4π²)∫f∧f | `NonAbelian-su2-saddle-charge` | 5(2⁴ の (1, 1) と (1, −1)。4 区間で 2.0526、外挿で 1.9997。参照実装で、16 区間 2.0032、4⁴ の (2, 1) で 4.016) | A | テストの場の面の角度は π/2。可換な場なので W = 0 |
| 格子に切り取った instanton(特異ゲージ)で、鞍点での電荷が +1。anti-instanton で −1 | (7)、(8)、(49)。BPST の解 | `NonAbelian-su2-instanton-charge`(4⁴、ρ = 6/5、4 区間での値 1.0136 を固定するだけ。収束は参照実装)。anti-instanton の位相の符号は `NonAbelian-su2-instanton-phases` | 5(8 区間で、4⁴ の ρ = 0.95、1.00、1.2 が 0.9975、0.9996、1.0034、6⁴ の ρ = 1.5 が 1.0024。4⁴ の ρ = 1.2 の外挿で 1.000004) | A(符号は、格子の和の前に、A の差分から決めた) | 4⁴ の ρ ≤ 0.90 では 0 に近い(8 区間で 0.01 以下。中心のまわりの超立方体で、s_h を選ぶ前に |q_h| > 1/2)。境界で場が不連続。面はすべて ξ = + |
| instanton の中心が面の中心にあるとき、位相の飛ぶ ρ が、面が −1 になる ρ(閉じた形で 0.55802)と合う | (23)(g₊ は u = −1 で定まらない)、(49) | `NonAbelian-su2-instanton-phases`(ρ = 1/2 と 3/5 での位相) | 5(4⁴。位相の符号が変わるのは 0.55801 と 0.55811 の間。飛びは 0.9973 × π/2) | A(閉じた形は内挿を使わない) | 面はすべて ξ = + |
| 中心が立方体の中心にあるとき、位相の飛ぶ ρ が、立方体の loop u_c(1/2) が −1 を通る ρ と合う(0.7551)。飛びは π | (28)、(54)(そこで \|ν_c\|₊₊ = 0)、(49) | 同上(ρ = 7/10 と 4/5 での位相) | 5(4⁴。法線が方向 1 と 4 の立方体で、同じ ρ。方向 1 の立方体で、tr u_c(1/2)/2 の最小は −1.0000000000、飛びは 0.9957π) | C(同じ内挿の関数から計算した 2 つの量が、同じ ρ を与える) | |
| 中心が超立方体の中にあるとき、電荷が飛ぶのは、その超立方体の位相が π を通る所(中心で ρ = 0.908) | (7)〜(9) | 同上(ρ = 9/10 と 19/20 での位相) | 5(4⁴ と 6⁴ で同じ位相。16 区間からの外挿の二分法。4 本の線分の上の 16 か所は参照実装の `long`) | C | 飛ぶ ρ の精度は 0.0002 ほど |
| 中心が link の中点にあるとき Q_s = 1(ρ = 0.05〜1.4)、格子点にあるとき 0(ρ = 0.2〜2.0) | (ここでの観察) | 同上(位相を 1 つずつ) | 5(4⁴、8 区間。格子点は 6⁴ でも) | C | 格子点の値は、そこの 8 本の link を 1 とする取り決めに依る |
| instanton の中心のまわりの面 p₀ を第 2 の方法で内挿すると、向き +t で Q_s = 0、−t で Q_s = 1 が、ρ に依らず続く。2 つの枝で、p₀ を含む 4 つの超立方体の位相の和は 2π 違う | (24)、(14)、(49) | `NonAbelian-su2-instanton-second-way` | 5(4⁴。ρ = 0.1〜1.6。4 つの位相は 16 区間からの外挿。和の差は 2π の 0.99996〜1.00000 倍) | A(差が 2π の整数倍であること)。値が ρ に依らないことは C | ξ = − は p₀ の 1 枚だけ。残りの超立方体は 8 区間 |
| 同じことが、p₀ を 6 つの面のどれに置いても成り立つ(混ざった種類の内挿の立方体を含む) | (39)、(43) | 同上(面 (1, 2)、ρ = 3/5) | 5(ρ = 0.5、0.6) | A(格子の回転) | |
| 立方体の loop が −1 になる所のまわりで、その立方体をはさむ 2 つの超立方体の位相が ∓2π 巻く。2 + min tr u_c は距離の 2 乗 | (28)、(54) | なし(参照実装) | 5(半径 0.02、0.05 の円。12 点と 24 点) | C | (ρ, c₁) の 1 つの平面の 1 点。\|ν_c\| が距離に比例すべきだという文は推論(v1.0.3 で数値で試した。この表の下の方の行) |
| 立方体の中への内挿が定まらない所の一覧の各項目(次の行の 1 つを除く)のまわりで、その立方体をはさむ 2 つの超立方体の位相が ∓1 回巻く。一覧にない所では巻かない | (54)〜(57)、(34)、(35)、(39)、(43)、(49) | `NonAbelian-su2-cube-singular-places` | 5(2⁴ の 1 つの場と 1 つの立方体。4 種類 × 4 か所と、向き 6 通り。半径 0.05、0.03) | B(式の実装が、同じ論文の一覧を再現)。逆向きに巻くことは A。回数は C | 高さは 1/4 と 3/4 だけ。ほかの 14 個の超立方体は追っていない |
| 混ざった種類の、g̃ の半分の u_c = +1 は、一覧にあるが、位相は巻かない。まわりの円の上の位相の差は、半径とともに小さくなる | (41)、(56)、(57) | 同上(1 件) | 5(半径 0.1、0.05、0.025。16 区間からの外挿) | C | h が定まらないことは (41) から読める。位相が連続に見えることは数値から |
| (49) は境界の立方体の項の和である:立方体を共有しない 2 本の link を変えると、位相の変化は、1 本ずつの変化の和になる(mod 2π) | (73) | `NonAbelian-su2-saddle-direction-lists` | 5(テスト用の場の 1 つの超立方体。共有しない対で 0.00014 以下、共有する対で 0.03 以上。可換な 2 次形式では厳密) | A | 面はすべて ξ = + |
| 可換な link での (49) の極限は、面の角度の 2 次形式(閉じた形) | (45)〜(49) | 同上(2 つのリスト) | 5(数値積分と 6×10⁻⁹) | B(導出は Claude) | 面の角度が π 未満。cup 積との関係は、2 つ下の行(v0.89.0) |
| (49) を軸の入れ替え・反転で書くと、超立方体ごとの値が変わる(384 通りが 96 組。可換な link では 48 通り)。閉じた格子での和と、なめらかな場での極限は変わらない | (書かれていない) | 同上(4 つのリストと、役割 1 の反転) | 5(テスト用の場の 1 つの超立方体。和は 3 つの版) | C | この実験が加える情報。面はすべて ξ = + |
| 可換な link での (49) の極限は、(1/2π) ×[16 通りの cup 積の規約の平均 − dM]。M は立方体の項 m_αβ m_βγ。16 通りのどれでもなく、線形結合でもない | (45)〜(49)。cup 積の取り方は arXiv:2406.06673 の脚注 22 | `NonAbelian-su2-abelian-cup-product` | 5(v0.88.0 の閉じた形とは、32 本の link の 2 次形式として厳密。SU(2) の関数とは、磁束 (1, 1) と雑音の場の 16 個の超立方体で 1.5×10⁻⁵(8 区間から。区間を 2 倍にするごとに 1/16)) | C(形は厳密な線形代数で見つけた。導出はない) | dn = 0 の場。面の角度は最も近い整数で折り返す。非可換な link での M は調べていない |
| 16 通りの規約の平均は、`Cup` に立方体の項 N の coboundary を足したもの(閉じた 2-cochain、4 次元) | (同論文にはない) | `Villain-Chen-abelian-instanton-number` | 3(記号的な基点。参照実装では、32 本の link の 2 次形式として厳密) | (論文との照合ではない) | N は、面ごとの項を除いて決まる(試した場で) |
| U(1) の I_h = (dC)_h/2π + (s∪s)_h と、その和が偶数の整数であること。C_c は Deligne 積の接続、I_h は θ 項 | arXiv:2406.06673 の (24)〜(26) | 同上 | 5(2⁴、磁束 z、乱数の a と n。有理数と π の厳密な計算。16 通りの規約と 3⁴ は参照実装) | A(Deligne–Beilinson 積の定義から書いてあった関数との一致) | ds = 0。(27) の水準は、式の形を比べただけ |
| 磁束 (1, 1) の可換な場で、(49) の和/2π が Σ (n∪n) = 2 になる | (49)、(8)。arXiv:2406.06673 の (26) | `NonAbelian-su2-abelian-cup-product` | 5(式の和は丸めまで 2。P の和は 8 区間からの外挿で 2.2×10⁻⁵ 以内) | A(整数性) | 2⁴ の 1 つの場。v0.84.0 の一定の磁束に、雑音を加えたもの |
| (64)(境界の 8 つの立方体の項の和)を Lüscher の内挿で計算したものは、冪を取る元が −1 から離れた場で、超立方体ごとに (49) に等しい。標準の線の順序に依らない | 付録 A の (64)、(72)、(74)。Lüscher の構成は arXiv:2303.10977 の (3.5)〜(3.20) | なし(`reference/su2luescher_reference.py`) | 5(試験用の場の 16 個の超立方体:角度 0.1 までで 2.7×10⁻⁶、0.3 までで 1.7×10⁻⁴(16 区間)。一定の可換な場では 1/N² で同じ極限) | A(別の論文が書き下した構成との一致。(64) の形は同論文のもの) | 面はすべて ξ = +。体積は面の上の積分(2π² の整数倍を除く)。plaquette が 1 に十分近い場(arXiv:2303.10977 の条件)は試していない。原論文は開いていない |
| 格子全体の和は、Lüscher の密度(arXiv:2303.10977 の (4.2))の和に等しい。格子点ごとの密度は別の配り方で、標準の線の順序に依る | 11 ページ、付録 A | 同上 | 5(4⁴ の磁束 (1, 1) で、3 つの和が外挿で 2 から 1.1×10⁻⁴ 以内。instanton(ρ = 1.2)で 1、試験用の場で 0) | A(整数性と、別の定義との一致) | 和の体積は面の上の積分。組み替えの式(予想)は外れた |
| (64) の 2π の整数倍の部分は、冪を取る元が −1 を通る所で変わる。それは、(49) の位相が π を通る所とは限らない | 付録 A(ゲージの選択の特異点) | 同上 | 5(instanton の 2 つの位置。ずれた中心で ρ = 0.827559 と 0.82495。体積の飛びは 1 つの立方体の 3 次元の積分で) | C(数値から読んだ) | この実験が加える情報。超立方体の中心では、2 つの大きさは区別できない(理由は分かっていない)。その間での (4.2) の和は計算していない |
| 内挿の定まらない所のうち、位相が 1 回巻く所では、零点からの距離に比例する因子と位相の積が 1 次式になる(その 2 乗や平方根では、ならない) | (11)、(54)〜(57)(\|ν_c\| の形は書かれていない) | なし(`reference/su2nuc_reference.py`) | 5((+, +) は instanton の 1 つの立方体:楕円の上の R が、冪 1/2 で 0.227、0.113、0.056、冪 1/4 で 0.097、冪 1 で 0.151 に残る。ξ = − は、試験用の場の 1 つの立方体の 6 か所) | C(数値から読んだ。因子の形はここでの選択) | この実験が加える情報。2 変数の面の中だけ。向きの零点では、比例より遅い。因子の積は試していない |
| 一覧にあって位相が巻かない項目(混ざった種類の、ξ = + の面の側の半分の u_c = +1)では、位相は微分できる | (56)、(57) | 同上 | 5(因子が一定の曲線の上で、位相の成分 1 が大きさに、成分 2 がその 2 乗に比例。2 か所と、対照の 2 か所) | C | この実験が加える情報。「距離に比例する因子を掛けると円錐になり、その 2 乗ならならない」は推論 |
| \|ν_c\| が零点で 0 にならないと、β_c を積分した重みは零点で極限を持たない。0 になれば連続 | (10)、(11)、(16) | なし(`reference/su2weights_reference.py`) | 5(零点のまわりの楕円の上の重みの幅:\|ν_c\| = 1 で 2.16、2.08、冪 1/2 で 0.81、0.41) | C(重みの形はここでの選択) | 1 つの零点。積分したのは、共有する立方体の β だけ |
| 補助の変数(s_h、β_c、面の ξ と k̂)を足すと、link を固定したときの P(Q = 1) は、鞍点での電荷が飛ぶ 3 種類の所を連続に通る | (4)、(9)〜(16)、3.3 節 | 同上 | 5(instanton の 3 つの位置。飛びの前後で 0.411 と 0.503、0.025 と 0.052(冪 1/2)、0.0024 と 0.0027。鞍点の値、\|ν_c\| = 1、第 1 の内挿だけ、では飛ぶ) | C(重みの形はここでの選択) | この実験が加える情報。Gauss 近似。面の族では、立方体の変数を鞍点に固定。値は、同論文が決めていない選択に強く依る |
| 種類ごとの因子の積(v1.0.3 の読み方から作った候補)は、位相が巻く所で 1 次の零点、巻かない所で 2 次の零点を持つ。零点から離れた所に折れがある | (11)、(54)〜(57)(\|ν_c\| の形は書かれていない) | なし(`reference/su2nucproduct_reference.py`) | 5(試験用の場の 1 つの立方体。8 か所で、積の R が大きさを半分にして 1.99〜2.40 分の 1。2 か所で、成分 0/m₀² が 0.0965 と 0.088〜0.078) | C(数値から読んだ。積の形はここでの推論) | この実験が加える情報。2 変数の面の中だけ。ほかの因子が小さい所とつなぎ目の近くでは、1 次式の範囲が狭い。折れは 2 本の線分で見ただけ |
| 混ざった種類のつなぎ目(u_c(1/2) = +1)で、位相の巻きは、u_c(y) = +1 の曲線(y < 1/2)から、t̂ が k̂₁ と反対の半直線に移る | (56) | 同上 | 5(2 つの超立方体の巻き数が、曲線の y = 0.45 で −1 と +1、y = 0.55 で 0、半直線で −1 と +1。(+, +) では 0) | C | この実験が加える情報。種類 (−, +) の 1 つのつなぎ目。つなぎ目そのものは見ていない |
| 't Hooft 線(dB が奇数の立方体の並び)のある格子で、link が可換なら、平坦な超立方体の (49) の位相の和は、−Σ q ×(線に沿う holonomy の、線の立方体の 8 つの角の平均)から、線の超立方体だけの項を引いたもの | (49)(背景場 B は同論文にない) | なし(`reference/su2thooft_reference.py`) | 5(4⁴、まっすぐな線 2 本。恒等式が 10⁻⁹、248 個の超立方体で位相と式の差が 5.9×10⁻⁸、holonomy をずらしたときの変化が 6 桁) | C(設定はここでの選択。式は v0.89.0 の式からの導出) | この実験が加える情報。16 通りの cup 積の規約で、Wilson 線の電荷は変わらない。可換でない link での線の超立方体の項、framing は、ない |
| 't Hooft 線の輪の、線自身の場(Σf² の最小)では、(1/2π) Σ f ∪_ε f は 16 通りのどの規約でも π Pf(n)/L⁴(n は B の面ごとの和)。規約ごとの Wilson 線は、輪を ±ε/2 だけ平行移動した 2 本に半分ずつ載る | (49)(背景場 B は同論文にない) | なし(`reference/su2thooftloops_reference.py`) | 5(4⁴ と 6⁴ の 26 配位、16 規約で 10⁻¹¹。乱数から作った co-exact な cochain でも) | C(設定はここでの選択。式は Leibniz の規則と Hodge 分解からの導出) | この実験が加える情報。可換な link だけ。線自身の場による framing への依存はない |
| 平坦な超立方体だけの位相の和には、線の超立方体を除いた分(Cnf、Mnf)だけ、輪の形への依存が残る。Mnf は (49) の軸の順序に依る | (49) | 同上 | 5(輪 C と、それを回転 (1 2 3) で置き直したもので、248 個の位相の和が −0.045239 と −0.064448。SU(2) の関数と式の差は 10⁻⁶ 以下) | C | この実験が加える情報。可換でない link での線の超立方体の項は、ない(v1.0.6 で、候補を 1 つ試した。この表の下の行) |
| 可換な link では、24 通りの軸の順序についての sign × (49) の平均は、16 通りの cup 積の規約の平均の 1/2π 倍に等しい(dM が消える)。平坦な超立方体の和の平均は、輪の置き方に依らない | (45)〜(49) | なし(`reference/su2thooftversions_reference.py`) | 5(32 本の link の 2 次形式として、分数で厳密。輪 C とその回転 (1 2 3) で −0.038936267。標準の順序だけでは −0.045239 と −0.064448) | C(v0.88.0、v0.89.0 の式からの導出) | 可換な link だけ。鏡映は要らない |
| 可換でない link で、S =(平坦な超立方体の (49) の、96 通りの取り方についての平均の和)+(線の超立方体の上の共変な項 K の和)は、雑音について 1 次では、可換な link の式に雑音の σ₃ の成分を入れた S1 に等しい | (49)(背景場 B、平均、K は同論文にない) | 同上(引数 `long`) | 5(4⁴、8 区間。輪 C の 3 つの乱数と輪 B。S − S1 は、雑音 0.1 で +0.002990、0.05 で +0.000786。線の超立方体の外の link を 1 にしても、96 通りの和の変化は 10⁻⁴ 未満) | C(平均と K はここでの選択) | この実験が加える情報。S の共変性は作り方によるもので、確かめた性質ではない。証明はない |
| 線に沿う holonomy を、線の磁束の向きから γ 傾いた軸で φ 回すと、S の変化は、区間を増やすと、回した link の対角成分(σ₃ を対角にする基底)の位相の和の符号を変えたもの −4 atan2(sin(φ/4) cos γ, cos(φ/4)) に近づく。1 次では −φ cos γ | 同上 | 同上(普段の実行は、標準の順序の和の、4・8・16 区間の値) | 5(まっすぐな線 2 本。標準の順序の和と式の差は、γ = π/3、φ = 0.4 で 1.6×10⁻⁴(8 区間)、2.1×10⁻⁵(16)、1.85×10⁻⁶(32)。S と式の差は 16 区間で 2.2×10⁻⁵。γ = 0 で −φ、γ = π/2 で 0) | C | v1.0.6 は、8 区間の値(誤差 2×10⁻⁴)から「どちらの閉じた式でもない」と書いた(誤り。v1.0.7 で直した)。試したのは 1 種類の回し方 |
| 24 通りの軸の順序だけの平均は、鏡映で共変にならない(役割 2・3 の鏡映が要る) | (49)(平均は同論文にない) | 同上(引数 `long`) | 5(輪 C、雑音 0.1。4 つの平均の差は、4、8、16 区間で 1.1×10⁻⁴、4.0×10⁻⁵、4.9×10⁻⁵。8 区間から 16 区間で、どの平均も 5×10⁻⁶ より動かない) | C | 1 つの配位 |
| K を全部の超立方体で足したもの(磁束ベクトルの cup 積)は、雑音について 1 次では S に等しく、2 次で違う。holonomy を回すと、−φ cos γ だけ変わる | (49)(K は同論文にない) | 同上(S の値は引数 `long`) | 5(雑音 0.1 の 5 つの配位で、S との差は −0.001467 〜 +0.002646。輪 C の 1 つの種で、(S − KA)/s² は、0.2646(雑音 0.1)、0.2132(0.05)、0.1853(0.025)、0.1703(0.0125)。前の 2 つは 8 区間、あとの 2 つは 16 区間の値。(S − S1)/s² は 16 区間で 0.299〜0.324(v1.0.9)。回したときの変化は、10⁻⁹ で −φ cos γ) | C | 2 次の係数を見たのは 1 つの輪と種だけ。1 次より先の S の閉じた式は分かっていない |
| instanton を切り取った場の族で、Q_s が 1 から 0 に飛ぶ大きさでの Wilson 作用 S/8π² は、中心が超立方体の中心と立方体の中心なら 6/11 より上、面の中心なら下 | (49)(Wilson 作用との比較と、6/11 は同論文にない) | なし(`reference/su2action_reference.py`) | 5(16⁴ で 0.6841、0.5969、0.4856。4⁴ で 0.7741、0.6470、0.5034。link の中点では、ρ → 0 で 6/π² = 0.6079 より下がらない。面の中心では、ρ が 0.5580 と 0.6093 の間で Q_s = 1、作用は 6/11 より下) | C(比べる相手は同論文にない。6/11 は 1 ループの数え方) | この実験が加える情報。1 つの族の中の値で、作用の最小ではない(最小の上限)。面はすべて ξ = +。重みと補助の変数の和は入っていない。場の切り取りのため、作用は L に依る |
| Q_s = 1 で Wilson 作用が 6/11 より下の場(面の中心、ρ = 0.57〜0.609)は、面 p0 の 2 通りの内挿と整数を v1.0.3 の重みで足しても、0 でない確率で電荷 1 を持つ | (7)〜(16)(重みの形は同論文にない) | なし(`reference/su2window_reference.py`) | 5(P(Q = 1) は、c = 1 で 0.0030〜0.0059、c = 0.001 で 0.048〜0.535、λ = 5 で 9.8×10⁻⁸〜2.7×10⁻⁷。電荷 1 の W₄ の指数 ÷ κ は 0.1563〜0.1667、何もない場の上の整数 1 つは 0.8345(κ = λ)) | C(重みの形はこちらの選択) | この実験が加える情報。表の値は選択(c、λ)に強く依る。κ、λ、c が決まった数なので、結合定数には依らない。足したのは 1 つの面の内挿と 4 つの整数。4⁴、1 つの族。v1.0.12:c = 1 の値は、これらの場に特有でない(Q_s = 0 の ρ = 0.554 でも 0.0024)。何もない場(作用 0)でも、整数 1 つの重みは 5.6×10⁻⁸(κ = 20)なので、ほかの変数を足した電荷には、6/11 と比べる数え方は、そのままでは当てはまらない。4⁴ の上で作用が 6/11 より下なのは ρ = 0.590 まで。v1.0.13:表の値は、どれも、立方体の角度を鞍点に置き、4 つの整数だけを足したもので、ほかの変数を全部足した確率ではない。角度を積分して、256 個の整数のどれかを 1 つ増やす重み ÷ 変えない重みは、λ = 5 で 3.2×10⁻³、λ = 20 で 1.6×10⁻⁵(ρ = 0.59、第 2 の内挿の 1 つの向き)。λ = 5 の値(約 10⁻⁷)は、確率の下の端ではない(この欄の「確率は選択に強く依る」を「表の値は」に直した)。v1.0.14:ρ = 0.59 で全部を足すと(角度は Gauss 近似、整数の変更は 1 つまで)、W₃ を v1.0.3 の小節のまま使えば、P(Q = 1) は λ = 5 で 3.18×10⁻³〜3.27×10⁻³(c = 1〜0.001)、λ = 20 で 1.52×10⁻⁵ で、c = 1 では、何もない場の値の 1.05 倍(c = 0.001、λ = 5 では 1.08 倍。v1.0.15 で c を書いた)。c の列は、W₃ の鞍点での値を内挿の重みに入れない選択 |
| \|ν_c\| と重みの関数、重みの最適化、配位の生成 | 3.3 節 | なし | | | 未 |

## 5. 符号規約(格子層)

- δ:`(δc)(x; μ₁<…<μₖ) = Σⱼ (−1)^(j−1) [ c(x+μ̂ⱼ; μⱼ を除く) − c(x; μⱼ を除く) ]`
- ∪:`(a∪b)(x; S) = Σ sgn(A,B) a(x; A) b(x+Â; B)`。S を前半 A(p 個)と残り B に分ける。
- ∪ᵢ:Jacobson–Sulejmanpasic, arXiv:2303.06160 の式 (A3)

  `a∪ᵢb − (−1)^(pq+i) b∪ᵢa = (−1)^(p+q+1+i) [ δ(a∪ᵢ₊₁b) − δa∪ᵢ₊₁b − (−1)^p a∪ᵢ₊₁δb ]`

  に従う。同論文の付録 A の成分公式(Chen–Tata, arXiv:2106.05274 に従うもの)を再現する。
- Steenrod の元の規約との差は `(−1)^(i(p+q+1))`(`SteenrodCupSign`)。
- Pontryagin 平方:`P(B) = B∪B − B∪₁δB`。

### 単体の上の cochain

頂点に順序のついた単体 `{v0 < … < vn}` の上では(`reference/simplicial_reference.py` で確認)

- δ:`(δc)(v0…v(p+1)) = Σₖ (−1)ᵏ c(v0 … vₖ を除く … v(p+1))`
- ∪:`(a∪b)(v0…v(p+q)) = a(v0…vp) b(vp…v(p+q))`
- ∪ᵢ(Steenrod):n = p+q−i として、切れ目 `0 ≤ j₀ < j₁ < … < jᵢ ≤ n` にわたる和

  `(a∪ᵢb)(0…n) = Σ ± a(0…j₀, j₁…j₂, …) b(j₀…j₁, j₂…j₃, …)`

  区間 `[0,j₀], [j₀,j₁], …, [jᵢ,n]` を交互に a と b に渡す。符号は、置換
  「a の頂点、続けて b の頂点のうち切れ目でないもの」の符号。`SimplexHigherCupTerms`。

この符号で、立方格子と**同じ形の (A3)** が成り立つ。したがって (A3) から従う恒等式は二つの格子で同じ形になる。
下の Pontryagin 平方の二つの恒等式と `a∪δa − δa∪a` の恒等式は、単体の上でもそのまま成り立つ(`Tests/Simplicial.wlt`)。
二つの格子が違うのは arity 3 からで、Hirsch 公式

`(a∪b)∪₁c = a∪(b∪₁c) + (−1)^(q(r−1)) (a∪₁c)∪b`

は単体の上では厳密に成り立ち、立方格子ではホモトピー H を除いてしか成り立たない(6 節)。
同じ式 `HigherCup[1][Cup[a, b], c] − …` を `SimplexCochainZeroQ` と `CochainZeroQ` に渡すと、True と False が返る。

### Steenrod 平方

p-cochain x に対し `Sq^k x = x ∪_(p−k) x` と置く(`SteenrodSquare[k][x]`。0 ≤ k ≤ p 以外では 0)。
同じ式を立方格子と単体の両方で評価できる(`reference/steenrod_reference.py` で確認)。

- `Sq^p x = x∪x`。`Sq⁰ x` の値は x の値の 2 乗で、2 を法として x そのものである。
- (A3) で a = b = x と置くと、どちらの格子でも

  `δ(Sq^k x) = (−1)^(p−k) (1 + (−1)^k) Sq^(k+1) x + δx ∪_(p−k) x + (−1)^p x ∪_(p−k) δx`

  が成り立つ。δx が偶数(x が Z₂ cocycle の整数への持ち上げ)なら、右辺は偶数で、Sq^k x は 2 を法とする cocycle になる。
- k が偶数のときは右辺の第 1 項が `±2 Sq^(k+1) x` なので、Sq^(k+1) x は Sq^k x の Bockstein を表す
  (コホモロジー類として。Adem 関係式 Sq¹Sq^(2m) = Sq^(2m+1) の cochain での形)。
- 値を 0, 1 に持ち上げた平坦な Z₂ 場 B では、`Sq¹B ≡ δB/2`(mod 2)が cochain の等式として成り立つ。
  1-form 場では `A∪A = δA/2` が厳密に成り立つ。K(Z₂, n)(n ≤ 3)のすべての単体で確かめている(6 節)。

### ∪ᵢ の構成

区間の鎖複体に Δ₀(e) = v₀⊗e + e⊗v₁、Δ₁(e) = −e⊗e を置き、ℤ/2 の標準分解の対角
`ψ(eᵢ) = Σⱼ (−1)^(j(i−j)) eⱼ ⊗ Tʲeᵢ₋ⱼ` によるテンソル積の公式で n 次元立方体へ延ばす。
結果は次の「語」による閉じた公式になる。cell の各方向に 1(a だけが伸びる)、
2(b だけが伸びる)、3(両方が伸びる、ちょうど i 個)を割り当て、
その方向より前にある 3 の個数を t とすると、

- 1 の方向:t が偶数のとき b をその方向に 1 ずらす
- 2 の方向:t が奇数のとき a をその方向に 1 ずらす
- 符号 `(−1)^e`、`e = i(i+1)/2 + #{k<l : wₖ∈{2,3}, wₗ∈{1,3}} + #{k<l : wₖ∈{1,2}, wₗ=3}`

### 検証済みの恒等式(格子ゲージ理論層)

いずれも cochain の厳密な恒等式で、`Tests/Gauge.wlt` に入っている。

- `P(B+δλ) − P(B) = δ[2λ∪B + λ∪δλ − B∪₁δλ] + 2λ∪δB + δB∪₁δλ − δλ∪₁δB`
- `P(B+Nc) − P(B) = 2N c∪B + N²(c∪c − c∪₁δc) − N δ(B∪₁c) + N(δB∪₁c − c∪₁δB)`
- `a∪δa − δa∪a = δ(a∪₁δa) − δa∪₁δa`
- modified Villain Chern–Simons(arXiv:2303.06160 式 (17))の 0-form ゲージ変換
  `a → a+δλ`、`φ → φ−kλ` で、ラグランジアンの変化は
  `δ[(k/4π) λ∪δa − k λ∪n + (k/2) δλ∪₁n]`。∪₁ の項がないと成り立たない。
- 同じ作用の大きいゲージ変換 `a → a+2πm`、`n → n+δm` での変化は
  `−(k/2) δ(m∪a) − kπ (m∪n + n∪m + m∪₁δn + δm∪m)`。

### ∪₁ は ∪ の導分ではない

単体的 cochain では Hirsch 公式 `(a∪b)∪₁c = a∪(b∪₁c) ± (a∪₁c)∪b` が成り立つが、
ここで使う立方格子の ∪₁ では、符号をどう選んでも、左右どちらの形でも成り立たない。
2 次元の 1-cochain では欠損は

`[(a∪b)∪₁c − a∪(b∪₁c) − (a∪₁c)∪b](x; 12) = −a(x; 2) b(x+2̂; 1) (δc)(x; 12)`

で、c が閉じていれば消える。3 次元でも、c が完全な 1-cochain なら、a, b の次数 (1,1)、(1,2)、(2,1) で
符号 (+, +) の Hirsch 公式が成り立つ。c が 2-cochain のとき(次数 (1,1,2))は、完全でも成り立たない。
Gerstenhaber operad の Leibniz 則が cochain の上ではホモトピーを除いてしか成り立たないことの、
具体的な形である。`Tests/Lattice.wlt` の `Lattice-Hirsch-defect`、`Lattice-Hirsch-closed`。
そのホモトピーは 6 節の arity 3 の演算 H で、すべての次数で式が書ける。

## 6. 橋

| 主張 | 関数 |
|---|---|
| (C*, ∪) は結合 operad As の代数 | `CupAlgebraOverAsQ` |
| ∪ᵢ は E∞ operad の arity 2 部分 W の作用。∪ᵢ は E_(i+1) の段にある | `EInfinityArityTwoQ` |
| 格子 cochain は Barratt–Eccles operad(E∞)の代数。arity 2 が ∪ᵢ | `EInfinityOperation`、`EInfinityLeibnizQ`、`EInfinityCompositionQ`、`EInfinityEquivarianceQ`、`EInfinityHigherCupQ` |
| Hirsch 公式は arity 3 のホモトピー H を除いて成り立つ | `HirschHomotopy`、`HirschFormulaQ` |
| C_n(k) の Betti 数 = Pₙ の arity k の成分の次数ごとの次元(H_*(Eₙ) = Pₙ の、次元での確認) | `LittleCubesHomologyQ` |
| 同じことを Barratt–Eccles operad の段 F_n で(組合せ的な Eₙ operad) | `BarrattEcclesHomologyQ` |
| 五角形方程式 ⇔ 結合則の書き換えの、位相つきの合流性(Mac Lane の coherence) | `MacLaneCoherenceQ` |
| 圏のデータ (w, c) は Bⁿ の次数 n+2 の cochain。Eₙ 構造 ⇔ cocycle(n = 1, 2, 3 がモノイダル、braided、symmetric) | `BarCochainValue`、`BarCoboundaryTable`、`BarCocycleQ`、`DeloopingClassificationQ` |
| A 上の Eₙ 構造の個数 = H_(n+2)(K(A, n)) の位数 | `EnStructureCount` |
| 平坦な Z_N ゲージ場の上の格子作用 `(k/N²) A∪δA` は K(Z_N, 1) の 3-cocycle で、四面体の上の値が `VecZN[N, k]` の associator | `FlatFieldCochain`、`DijkgraafWittenWeight`、`DijkgraafWittenAssociatorQ` |
| `(p/2N) P(B)` は K(Z_N, 2) の 4-cocycle で、その類の位数は `ZNAnyons[N, p]` の spin p/2N の分母 | `PontryaginWeight`、`PontryaginSpinQ` |
| 平坦な Z₂ 場の Steenrod 平方:`Sq¹B` は Bockstein `δB/2`(cochain として)。`(1/2) Sq^k B` は K(Z₂, n) の R/Z 値の cocycle | `SteenrodBocksteinQ`、`SteenrodWeight` |
| `(1/2) Sq²` の類は K(Z₂, 2)(`(1/2) B∪B`)と K(Z₂, 3)(`(1/2) C∪₁C`)で位数 2。braided な構造、symmetric な構造としての fermion | `SteenrodFermionQ` |
| 平坦な Z_N 場は平坦な Villain 場。偶数 level k の U(1) Chern–Simons のラグランジアン/2π は K(Z_N, 1) の cocycle で、level −k/2 の Dijkgraaf–Witten の類 | `FlatVillainField`、`ChernSimonsWeight`、`ChernSimonsDijkgraafWittenQ` |
| level K の U(1) Chern–Simons の Z_N 1-form 対称性のアノマリーは、電荷 K/N の線の類 `(p/2N) P(B)`、p = K/N。その spin K/2N² がゲージ化できるかどうかを決める | `ChernSimonsOneFormAnomalyQ` |
| 近似定理 CₙX ≃ ΩⁿΣⁿX(X 連結)の、有理 Poincaré 級数での確認:H̃_*(X) の上の自由 Pₙ-代数 = H_*(ΩⁿΣⁿX; Q) | `ApproximationTheoremQ` |
| 近似定理の Z₂ 係数・n = 2 の場合:braid 群の Z₂ 係数 Betti 数 = Kudo–Araki の多項式代数 x, Qx, QQx, … の次元 | `ApproximationTheoremModTwoQ` |
| braided な圏は、対象を載せた little squares の配置の道に位相を与える。反時計回りの入れ替えが braiding c(a, b) | `PathBraidingPhase` |
| その位相は operad の合成と両立する。1 個が 2 個の列を越える道が六角形 1、2 個の列が 1 個を越える道が六角形 2 | `BlockBraidingQ`、`HexagonFromPathsQ` |
| 3 次元では 2 つの半回転がホモトピックで、位相が一致する条件は symmetric | `SymmetricFromPathsQ` |
| 四次元トーラス上の 't Hooft flux での重み `(p/2N)ΣP(B)` = flux の相互 braiding | `PontryaginFluxPhase`, `FluxBraidingPhase` |

### 格子 cochain は E∞ 代数

Barratt–Eccles operad の元 s(arity r、次数 m)と cochain a₁, …, a_r(次数 p₁, …, p_r)に対し

`θ_s(a₁, …, a_r)(x; S) = Σ_項 c ∏ⱼ aⱼ(x + shiftⱼ; Sⱼ)`

と置く(項は `CubeCoaction[s, |S|]`。次数は Σpⱼ − m)。`EInfinityOperation[s][a1, …, ar]`。
次の三つが成り立ち、cochain は E∞ operad の代数になる:

- (L) `δθ_s(a) = (−1)^m [ Σⱼ (−1)^(p₁+…+p_(j−1)) θ_s(…, δaⱼ, …) − θ_(ds)(a) ]`
- (C) `θ_(s∘ⱼt)(a) = (−1)^(|s||t| + |t|(p₁+…+p_(j−1))) θ_s(a₁, …, θ_t(aⱼ, …), …)`
- (E) `θ_(s·π)(a₁, …, a_r) = ± θ_s(a_(π⁻¹(1)), …, a_(π⁻¹(r)))`。符号は、pᵢ が奇数である i についての π(i) の並びの符号

語 `{1,2}` は ∪、`{1,2,3}` は三重の ∪ で、arity 2 の元は高次 cup 積そのものである:

`θ_(eᵢ)(a, b) = (−1)^(i(p+q) + i(i−1)/2) a ∪ᵢ b`

5 節の (A3) は (L) の arity 2 の場合にあたる。arity 3 以上の元は、∪ᵢ を合成するしかたの間のホモトピーを与える。

**Hirsch 公式**:`Ξ = {{1,2,3},{1,3,2},{3,1,2}}`(`HirschElement[]`、F₂ の元)、`H = θ_Ξ` とすると、
すべての次数 p, q, r ≥ 1 で

`(a∪b)∪₁c − a∪(b∪₁c) − (−1)^(q(r−1)) (a∪₁c)∪b = (−1)^(p+q+r) [ δH(a,b,c) − H(δa,b,c) − (−1)^p H(a,δb,c) − (−1)^(p+q) H(a,b,δc) ]`

`dΞ` の三つの項が左辺の三つの項にあたる。H は plaquette 上では 1 項

`H(a,b,c)(x; 12) = −a(x; 2) b(x+2̂; 1) c(x; 12)`(次数 (1,1,2))

で、3-cell 上では次数 (1,1,3)、(1,2,2)、(2,1,2) のそれぞれに 3 項(Ξ の作用の項は合わせて 9 個)。
c が 1-cochain のときは H = 0。5 節の欠損の式はこの特別な場合である。
Ξ の table reduction は 0 なので、surjection operad が作用する場合(単体的 cochain)には H = 0 で、
Hirsch 公式は厳密に成り立つ。立方格子ではテンソル積を通して作用するので H が残る。

検査はどれも一般の cochain と記号的な基点で行う(その次元のすべての格子での証明)。
(L)・(C)・(E) は 3 次元で arity 2 と 3 の元について、Hirsch 公式は 2、3、4 次元で検査している。

recognition theorem の物理的な中身:p-form 対称性の欠陥は余次元 p+1 で、横方向 ℝ^(p+1) での
融合が E_(p+1) 構造を持つ。可逆なら Ω^(p+1)B^(p+1)A と同値で、背景場は格子上の
(p+1)-cocycle になる。群 A 上の Eₙ 構造は H^(n+2)(K(A, n); U(1)) で分類される。
Z_N では n = 2 が N·gcd(2,N) 個(二次形式)、n = 3 が gcd(2,N) 個で、
`Tests/EnCategories.wlt` がこの個数を数えている。同じ個数を、この節の最後の小節で bar 構成から直接計算する。

C_n(2) ≃ S^(n−1) も同じ区別を与える。n = 1 は 2 成分(積が非可換)、n = 2 は円周
(braiding があり、2 回かけても自明でない)、n = 3 は球面(symmetric)。
`SimplicialBetti[SeparationNerve[n]]` がこれを計算する。
S^(n−1) の次数 0 の類が積、次数 n−1 の類が括弧で、これが Pₙ の生成元である。

k 個の立方体では、対ごとに「どの軸に沿って、どちらが先にあるか」を選ぶ。選び方 c ごとに、
それを満たす配置の集合 V_c は端点の線形不等式で切り出されるので凸で、交わりも凸である。
V_c は C_n(k) を覆うから、その脈体が C_n(k) のホモトピー型を与える(`SeparationNerve[n, k]`。
facet は「各軸に沿った立方体の全順序」の n 個組)。計算では、facet による被覆の脈体に移して
小さくする(`FacetNerve`。facet どうしの交わりは単体か空なので、ホモトピー型は変わらない)。
C_2(3) の Betti 数は 1, 3, 2 で、Gerstenhaber operad の arity 3
(積だけの元 1 個、括弧 1 個の元 3 個、括弧 2 個の元 2 個)に一致する。
この方法で計算できるのは k = 2 と (n, k) = (1, 3)、(1, 4)、(2, 3) まで。

### Eₙ 構造は BⁿA の上の cocycle

点付きの圏のデータは、反復 bar 構成(3.6)の上の、位相に値を持つ cochain になる:

`φ[a|b|c] = w(a, b, c)`、`φ[a‖b] = c(a, b)`(懸垂した生成元 `[x]` の上では x の上の値)

その余境界、つまり次数 n+3 の生成元の微分の上の値は、五角形と六角形の式(3.7 の式の左辺 − 右辺)そのものである:

- B¹:`[a|b|c|d]` の上で五角形
- B²:`[[a|b|c|d]]` の上で −五角形、`[a|b‖c]` の上で六角形 2、`[a‖b|c]` の上で六角形 1
- B³:B² の生成元の懸垂の上で、符号が逆の同じ式。`[a|||b]` の上で `−(c(a,b) + c(b,a))`
- B⁴:次数 7 に新しい生成元がないので、条件は B³ と同じ

したがって、単位対象で消えるように正規化したデータについて

- モノイダル(E₁)⇔ B¹ の 3-cocycle
- braided(E₂)⇔ B² の 4-cocycle
- symmetric(E₃ 以上)⇔ B³ の 5-cocycle

が成り立つ(`BarCocycleQ`、`DeloopingClassificationQ`)。A 上の Eₙ 構造は K(A, n) の (n+2)-cocycle であり、
「n 回 deloop できる圏」である。recognition theorem(群的な Eₙ 代数は n 重ループ空間)の、この設定での中身がこれである。

- **同値は coboundary**:`ψ[a|b] = f(a, b)` と置くと、f によるゲージ変換(3.7)で φ は `(−1)^(n−1) δψ` だけ変わる。
  同値な圏は同じコホモロジー類を与える。
- **個数**:U(1) は可除なので H^(n+2)(K(A, n); U(1)) = Hom(H_(n+2)(K(A, n)), U(1))。構造の個数は H_(n+2) の位数で、
  Z_N では N、N·gcd(2,N)、gcd(2,N)(`EnStructureCount`)。Z₂ × Z₂ では 8、32、4。
- **spin と相互 braiding は cycle の上の値**:`[a‖a]` と `[a‖b] + [b‖a]` は B² の cycle で、cocycle の値は
  spin `c(a,a)` と相互 braiding である。Z_N の生成元の spin の分母は N·gcd(2,N) まで取れて、
  `[1‖1]` の類が H₄(K(Z_N, 2)) を生成する(二次形式による分類)。semion(spin 1/4)は H⁴(K(Z₂, 2); U(1)) = Z₄ の生成元である。
- **symmetric なら boson か fermion**:B³ ではこれらの cycle が境界になる。
  `d[a|||b] = −[[a‖b] + [b‖a]]`、`d[a|||a] = −2[[a‖a]]`。
  5-cocycle の上では相互 braiding が消え、spin の 2 倍が 0 になる。H₅(K(Z_N, 3)) = Z_gcd(2,N) で、N が偶数のときの自明でない 5-cocycle が fermion(`SuperVec[]`)である。
- **物理**:K(A, n) への写像は n-form の A ゲージ場(背景場)で、(n+2)-cocycle の引き戻しは n+2 次元の位相的作用、
  すなわち (n−1)-form 対称性のアノマリーの inflow 作用である。n = 2、A = Z_N では Pontryagin 平方 `(p/2N)·P(B)` で、
  p は 2N を法とする整数(N が奇数なら偶数だけ)、あわせて N·gcd(2,N) 個。`ZNAnyons[N, p]` の p と同じものである。

### 格子の作用は K(A, n) の cocycle

K(Z_N, n) の k-単体は、k-単体の上の平坦な Z_N 値 n-form 場である(3.6)。その値を 0, …, N−1 の整数に持ち上げると
整数 cochain になり(`FlatFieldCochain`)、5 節の単体の上の演算で格子の作用を評価できる。持ち上げた場は閉じていない
(δÃ は N の倍数)。作用の値は 1 を法として K(Z_N, n) の cocycle になり、圏のデータと次のように対応する。

- **n = 1(Dijkgraaf–Witten)**:`(k/N²)(A∪δA)(0123) = (k/N)·a·carry(b, c)`(a, b, c は辺 01, 12, 23 の上の値)。
  これは `VecZN[N, k]` の associator `w(a, b, c)` と、すべての平坦な場の上で値として一致する。
  K(Z_N, 1) の 3-単体は bar 構成の語 `[a|b|c]` と同じものなので、6 節の前の小節の φ そのものである。
  k = 1 の類は H³(K(Z_N, 1); U(1)) = Z_N を生成する。
- **n = 2(Pontryagin 平方)**:`(p/2N) P(B)(01234)`、`P(B) = B∪B − B∪₁δB`。N が偶数なら任意の p、
  N が奇数なら偶数の p で cocycle になる。その類の位数は 2N/gcd(p, 2N) で、`ZNAnyons[N, p]` の生成元の
  spin p/2N の分母に等しい。p = 1(N が偶数)、p = 2(N が奇数)の類が H⁴(K(Z_N, 2); U(1)) = Z_(N·gcd(2,N)) を生成する。
  N = 2 では p = 1 が semion(位数 4)、p = 2 が fermion(位数 2)。
- **∪₁ の項は必要である**:`(1/2N) B∪B` だけでは cocycle にならない(N = 2 で確認)。`(1/N) B∪B` は cocycle で、
  N = 2 では fermion の類である。2N を法とする精密化に ∪₁ が要る。

- **n = 3(Steenrod 平方)**:Z₂ の 3-form 場 C に対し `(1/2) Sq²C = (1/2) C∪₁C` は K(Z₂, 3) の 5-cocycle で、
  その類の位数は 2。H⁵(K(Z₂, 3); U(1)) = Z₂ の生成元で、前の小節の「自明でない 5-cocycle = fermion」の、格子の作用としての形である。
  n = 1 の `A∪δA`(モノイダル)、n = 2 の `P(B)`(braided)に続く、symmetric(E₃ 以上)の場合にあたる。
  - cocycle であることは 5 節の `δ(Sq^k x)` の式から従う:`δ(C∪₁C) = −2 C∪C + δC∪₁C − C∪₁δC` で、δC が偶数なら右辺は偶数。
    K(Z₂, 3) の 6-単体は 2²⁰ 個あるので全数検査はしていない(参照実装で乱数の 2 万個。退化した 5-単体の上で 0 であることは全数)。
  - 類の位数は、5 次元の cycle の基底(退化していない 5-単体は 958 個)の上の値から求める。面 0 と面 5 が一致し、
    ほかの面がすべて退化している 5-単体が 1 個あり、それ 1 個で cycle になっていて、その上の重みが 1/2 である。
  - 物理では、3+1 次元の 2-form Z₂ 対称性(生成する線が fermion の世界線)のアノマリーの inflow 作用 `(1/2)∫Sq²C` にあたる。
- **`(1/2) Sq^k B` の一般の形**:K(Z₂, n) の (n+k)-単体の上の R/Z 値の cocycle である(`SteenrodWeight[n, k]`)。
  n = 2、k = 2 は `(1/2) B∪B` で、p = 2 の重み `(2/4) P(B)` と値として一致する(fermion、位数 2)。
  k = 1 は `δ(B/4)` で、類は自明(n = 1, 2, 3 で確認)。

- **U(1) から Z_N へ**:平坦な Z_N 場(整数への持ち上げ Ã)は、Villain 場 `(2πÃ/N, δÃ/N)` として曲率 0 の U(1) 場である
  (`FlatVillainField`)。この上で 3.9 の Chern–Simons のラグランジアンは `2π × (−k/2N²) δÃ∪Ã` になる(`ChernSimonsWeight`)。
  k が偶数なら K(Z_N, 1) の 3-cocycle で、その類は level −k/2(mod N)の Dijkgraaf–Witten の類、つまり `VecZN[N, −k/2]` の associator である
  (`ChernSimonsDijkgraafWittenQ`。N ≤ 5 で確認)。k が奇数なら cocycle にならない(spin 構造のない格子では level は偶数)。
  微分コホモロジー(Deligne)の作用が、平坦な場の上で群コホモロジー(K(A, n) の cocycle)に落ちることの、最初の例である。

n = 2、3 では、cocycle を cochain として bar 構成の (w, c) と比べること(Eilenberg–MacLane の比較写像)はまだしていない。
比べているのは類の位数である。

### 近似定理

May の近似定理は、連結な X に対して CₙX ≃ ΩⁿΣⁿX を主張する(recognition theorem の証明の中心)。
有理ホモロジーでは、左辺は H̃_*(X) の上の自由 Pₙ-代数(Pₙ = H_*(Eₙ)、F. Cohen)、右辺は 3.6 のループ空間の計算である。
`ApproximationTheoremQ[n, degrees, kmax]` は、球面の楔 X について、両辺の次元が arity(生成元の個数)ごと、
次数ごとに一致することを確かめる。左辺は 3.4 の指標から、右辺は Hilton–Milnor と Milnor–Moore から計算するので、
二つは独立な計算である。

- 球面 1 個:次数 d の類 x の上の自由 Pₙ-代数は、n+d が奇数なら S(x)、偶数なら S(x, [x, x])。
  括弧の次数は n−1 なので `[x, x]` は n+d が偶数のときだけ 0 でなく、次数は 2d+n−1。これは ΩⁿS^(n+d) の有理ホモロジーで、
  `[x, x]` は S^m(m = n+d が偶数)の Whitehead 積 `[ι, ι]`、つまり π_(2m−1)(S^m) ⊗ Q の生成元にあたる。
- n = 1, 2, 3、球面 1 個(d ≤ 4)と楔(次元 (1,1)、(1,2)、(2,3)、(1,1,1)、(1,2,3))で arity 4 まで確認している。
- n を取り違えると一致しない(次数 2 の類の上の自由 Gerstenhaber 代数は `[x, x]` を持つが、Ω³S⁵ にはない)。

写像 α: CₙX → ΩⁿΣⁿX そのものは 3.2 の `ApproximationMap` で、代数の射であることまで確かめている。
ここで確かめているのは次元の一致で、α が弱同値であること(両側 bar 構成を使う証明)は計算の外にある。

**1 点の上の自由 E₂-代数:braid 群**。X = S⁰(1 点と基点)では C₂X は無順序の配置の空間の和 ⊔ₖ C₂(k)/S_k で、
そのホモロジーは braid 群のホモロジーである(3.5)。

- 有理係数:Betti 数は 1, 1(k ≥ 2)。次数 0 の類 x の上の自由 Gerstenhaber 代数の arity k の部分
  `x^k`、`x^(k−2)[x, x]` と一致する(`FreeAlgebraDimensions[PoissonOperad[2], {0}, 4]`)。
- **Z₂ 係数**:`b_j(Br_k; Z₂)` は「k を 2 の冪 k − j 個の和に書く方法の数」に等しい(Fuks)。これは重み 2^i・次数 2^i − 1 の類
  x, Qx, QQx, … の上の多項式代数の次元である。有理係数では `[x, x]` の 2 乗は 0 だが、Z₂ 係数では括弧の代わりに
  Kudo–Araki(Dyer–Lashof)作用素 Q が現れ、Qx が `[x, x]` の位置(重み 2、次数 1)にいる。
- X = S^d(d ≥ 1)では、Z₂ 係数の Thom 同型で左辺は braid 群のホモロジーを次数 dk だけ上げたものになり、
  右辺は Ω²S^(d+2) の Z₂ 係数ホモロジー(3.6 の `KudoArakiDimensions`)である。
  `ApproximationTheoremModTwoQ[d, kmax]` が k ≤ kmax で両者の一致を確かめる(k ≤ 8、d ≤ 3)。
  Thom 同型と Kudo–Araki の定理は使っている事実で、ここで計算しているのは braid 群の側である。
- Z₃ 係数で最初の新しい類は H₄(Br₆) に現れる(Z₃)。

**統計**。同じ対象 k 個の上では、braid 群は H₁(Br_k) = Z を通して作用する:`BraidPathPhase` は spin × braid の指数和になる
(1 つの角度 θ を持つ anyon)。little 3-cubes と対称群では H₁ = Z₂ で、boson と fermion しかない。
前の小節の `SymmetricFromPathsQ` と同じことの、ホモロジーによる形である。

### little squares の道と braiding

E₂ 構造が braiding であることを、3.2 の little squares の道の側から読む。braided な圏は、各正方形に対象を載せた
配置の道に位相を与える。道の braid を `PathBraid` で読み、対象を左から並べた右寄せの積の上で `BraidPathPhase` を取る
(`PathBraidingPhase[cat, objects, path, {s0, s1}, steps]`)。反時計回りの入れ替え(左の a が下を通って右の b と入れ替わる)を
c(a, b) とする。これは平面の向きの選び方で、逆に取ると `c′(a, b) = −c(b, a)` の圏になる。

- 同じ対象 2 つの半回転は spin c(a, a)、1 周は相互 braiding である。semion で 1/4 と 1/2。toric code の e と m では、
  半回転は c(e, m) = 1/2 または c(m, e) = 0(どちらが左かで変わり、ゲージにも依る)、1 周は 1/2(不変量)。
- **operad の合成との両立が六角形である**:`SwapPath[2]` の 2 つの正方形に m₁ 個と m₂ 個の正方形の列を入れた道の位相は

  `−R + c(A, B) + R′`

  に等しい(`BlockBraidingQ[cat, {m1, m2}]`)。A, B は 2 つの列の積、c(A, B) は `SwapPath[2]` そのものに A, B を載せた位相、
  R, R′ は「列ごとにまとめた積」から右寄せの積への再結合の位相(入れ替えの前と後)。
  (m₁, m₂) = (1, 2) の等式は六角形 1 の式、(2, 1) は六角形 2 の式そのもので(差が、六角形の左辺 − 右辺の符号を変えたもの)、
  任意のデータで同値である(`HexagonFromPathsQ` ⇔ `HexagonQ`)。第 2 引数についてだけ加法的な braiding
  `c(a, b) = a²b/3`(Z₃)は (1, 2) だけを満たす。
- 長い列は六角形と五角形から従う。braided な圏で (2, 2)、(1, 3)、(3, 1)、(2, 3) を確かめている。
  `ZNAnyons[5, 3]` は六角形を満たし五角形を満たさないデータで、(1, 2) と (2, 1) は通り、(2, 2) で落ちる。
- **3 次元**:`SwapHomotopy` の両端の braid は `{1}` と `{−1}` で、位相は c(a, b) と −c(b, a)。little 3-cubes の道の
  ホモトピー類だけで位相が決まるには両者が等しいこと、つまり symmetric であることが要る
  (`SymmetricFromPathsQ` ⇔ `SymmetricBraidingQ`)。同じ対象の入れ替えは ±1(boson か fermion)になる。
  E₃ 以上が symmetric であること、3+1 次元に anyon がないことの、道による形である。

ここで計算しているのは、標本点から読んだ braid とその位相である。平面の配置の道のホモトピー類が braid で
分類されること(配置空間が K(π, 1) であること)は古典的な事実として使っていて、計算の外にある。
一般の道について位相が operad の合成と両立すること(coherence)も、確かめているのは上に挙げた列についてだけである。

## 7. 道筋と到達判定

| 段階 | 作るもの | 到達判定 | 状態 |
|---|---|---|---|
| 1 | 木、∘ᵢ、自由 operad、書き換えによる商、End、公理検証器。格子層(δ、∪、∪ᵢ) | As の成分が各 arity で 1 個。(C*, δ, ∪) が dg 結合代数。∪ᵢ が文献の成分公式と (A3) を満たす | 実装済み |
| 1b | 対称群作用と同変性、Com。線形結合と Lie(shuffle 木) | 同変性の検証が通る。Lie の成分次元が (n−1)! | 実装済み |
| 2 | little intervals、A∞ operad(自由 dg operad) | 公理が端点を記号にして通る。d²=0。associahedron の面の総数 1, 3, 11, 45。A∞ が As の分解 | 実装済み |
| 3 | little 2-cubes、Gerstenhaber operad、Pₙ | C_n(2) ≃ S^(n−1)。k 点成分の Poincaré 多項式が ∏(1+jt) | 実装済み(Pₙ の次元は arity 4 まで、参照実装で arity 5 まで。Betti 数との照合は、脈体で k = 2 と (n, k) = (2, 3)、Barratt–Eccles の段で (3, 3) まで、参照実装で (2, 4) と (4, 3) まで) |
| C | 点付き Eₙ モノイダル圏、coherence、braid 群の作用 | 五角形・六角形・分類の個数。coherence が長さ 6 まで | 実装済み(little squares の道の braid とその位相、六角形 = operad の合成との両立まで。parenthesized braids を operad として扱う一般の coherence は未着手) |
| G | 多重線形展開、ゲージ変分、作用、補正項の探索 | 5 節の恒等式が通る。Chern–Simons の ∪₁ の補正項が線形方程式の一意な解として出る | 実装済み(補正項の探索は、与えた候補の線形結合の中から。候補の自動生成は未着手) |
| V | Villain 形式の U(1) 場、Deligne–Beilinson 積、構成的な格子作用 | 積がゲージ同値類の上で定まる。BF と Chern–Simons が積から出る。平坦な Z_N 場の上で Dijkgraaf–Witten になる | 実装済み(対象、ゲージ変換、積、BF、Chern–Simons、Z_N への制限、積の可換性のホモトピー、θ 項と Witten 効果、differential cochain としての定式化、Chern–Simons の零モードの数、奇数 level の障害と三次元トーラスの上でそれを消す符号、その符号と境界条件の対応、Čech–de Rham の形の cocycle、背景場と 1-form 対称性のアノマリー、星積とその積分が level 2 の作用に等しいこと、符号の局所的な式(Grassmann 積分)、framing のある Wilson loop とその spin・絡み、双対格子の三角形分割の cocycle の上の符号と、その Grassmann 積分・w₂ の代表、arXiv:2601.15939 の式との照合、コンパクトな link 変数からの Villain 場と、その位相電荷・Chern–Simons の位相)。一般の三角形分割、力学(Monte Carlo)は未着手 |
| 4 | E∞ operad(Barratt–Eccles、table reduction で surjection へ)、Eₙ フィルトレーション、cochain への作用 | eᵢ ↦ (1,2,1,2,…) の作用が ∪ᵢ を再現。三つの法則 (L)・(C)・(E)。Hirsch 公式のホモトピー | 実装済み(surjection operad の合成は未実装) |
| 5 | 単体的対象、bar 構成 B(Σⁿ, Cₙ, X) | 反復 bar 構成で作った BⁿA のホモトピー群が次数 n の A だけ。近似定理を有理 Poincaré 級数の一致で確認 | 離散群の場合を実装済み(BⁿA のホモロジーとホモトピー群、Eₙ 構造 = BⁿA の cocycle、格子の作用 = K(A, n) の cocycle)。ΩⁿY への little cubes の作用と近似写像 α は実装済み。近似定理は、球面の楔について有理 Poincaré 級数の一致を arity 4 まで確認済み。n = 2 の Z₂ 係数では球面 1 個について重み 8 まで(braid 群のホモロジーと Kudo–Araki の多項式代数)。両側 bar 構成 B(Σⁿ, Cₙ, X) そのものは未着手 |

次の候補(研究で使う計算機としての方向。cochain の式を入れると、ゲージ変分・補正項・アノマリーの類が出てくること):

- **補正項の探索の続き**:最初の版(与えた候補の中から係数を解く)は 3.8 節にある。次は、次数を指定して ∪ᵢ と E∞ の演算から候補を自動的に並べること、
  整数性(2π × 整数になるか)を条件に入れること、単体の上で解くこと
- 奇数 level の続き:障害が fermion の類 `(1/2) P(B)` であること、三次元トーラスの上でそれを消す 8 個の符号と境界条件との対応、
  符号の局所的な式(立方格子と、双対格子の三角形分割の上の Gu–Wen 型の Grassmann 積分。後者では w₂ の代表がすべての辺の和)、
  framing のある Wilson loop(電荷 k の線が fermion であること)、アノマリーの Čech の形は 3.9 節にある。
  次は、一般の三角形分割された 3 次元多様体(トーラス以外、w₂ の代表の一般の式)、開いた線と monopole 演算子、
  正準量子化(arXiv:2401.09597)の線の演算子との照合、文献の Majorana の重みとの項ごとの照合
- Ikeda の格子 Deligne–Beilinson コホモロジー(arXiv:2601.15939)との比較の続き:Villain 場から Čech–de Rham の cocycle への写像、
  星積の積分が level 2 の Chern–Simons の作用に等しいこと、同論文の cycle・積・半整数の積分・(13.1) との照合は 3.9 節にある。
  次は、逆向きの写像(一般の 3 つ組から Villain 場へ)、同論文の cycle と全順序の積に合わせた符号 z、Hodge 分解と経路積分(同論文の 8〜11 節)
- 格子ゲージ理論への橋:U(1) の link 変数から Villain 場を作ること、admissibility、4 次元の位相電荷、3 次元の Chern–Simons の位相は 3.9 節にある。
  cochain の式を配列の上で評価すること(`CochainArray`)は 3.8 節にある。Wilson loop と Polyakov loop を link 配位から読むこと、
  実行時間(4 次元の 16⁴ で約 1 秒)も 3.9 節にある。次は、相関関数と 't Hooft loop、配位の集まりの上の平均を取る枠組み、
  Lüscher の位相電荷との符号・規格化の照合、SU(N) の位相電荷の構成との比較
- 力学への橋:Villain の重みと、Z_N の模型の厳密な双対性(cochain 複体の上の Poisson の和公式)は 3.9 節にある。
  自由場としての modified Villain(Wilson loop の期待値の厳密な式:格子 Coulomb エネルギーと flux の sector の θ 関数)、その分配関数と
  厳密な双対性(β と 1/(4π²β))、元の Villain 模型の monopole の sector の重み、sector についての和としての期待値
  (Wilson loop、XY 模型の 2 点関数。小さい格子で整数の双対模型と一致)も 3.9 節にある。
  大きい格子のための数値版(`Method -> "Fourier"`。16³ や 8⁴)、並進で移り合う sector の和(`Method -> "Translations"`)、
  すべての対の和と希薄さの目安(`VillainMonopolePairExpectation`)も 3.9 節にある。対 1 つまでの和が使えるのは monopole が希薄なときだけで、
  3 次元の大きい格子では β がかなり大きくないと希薄にならない。
  't Hooft 演算子と、Wilson 演算子と入れ替わる厳密な双対性(`VillainTHooftExpectation`、`VillainDualCochain`)も 3.9 節にある。
  θ 項を入れた 4 次元の分配関数と、その SL(2, ℤ)(`VillainThetaFactor`。monopole がないので、θ は flux の sector にだけ効く)も 3.9 節にある。
  θ 項のもとでの 't Hooft 演算子(`VillainDyonExpectation`。monopole が電荷 θ/2π を持つ Witten 効果と、厳密な θ → θ + 2π)も 3.9 節にある。
  次は、θ ≠ 0 での演算子を含む S 変換(arXiv:2201.09468 の、自己双対性を保つ θ 項との照合)、2 次元の例(arXiv:2505.19412)、希薄でない領域のための配位の生成
  (整数の双対模型か Villain 模型の Monte Carlo)
- Z_N の背景場の続き:アノマリーの類と level kN² との関係は 3.9 節と 6 節にある。次は、背景場を入れた作用のゲージ変分(背景場のゲージ変換を含む)、
  ゲージ化した理論の線、`F_A∪₁F_B` のような格子に固有の項の系統的な扱い
- 混合アノマリー(K(A, n) の積の上の cocycle)と 2-group(`δB = β(A)`)
- **非可換ゲージ群の Villain 化(大きな目標。実装したのは、U(1)、有限の中心による拡大、SU(2) の内挿の関数と鞍点の式 (49) の数値積分まで)**:Villain 化を高次の圏の言葉で一般化して、SU(N) の格子 Yang–Mills 理論に
  Chern–Simons 項、instanton 密度、Yang monopole を定める J.-Y. Chen の構成(arXiv:2406.06673。multiplicative bundle gerbe を使う)と、
  その SU(2) での具体的な構成(Zhang–Chen, arXiv:2411.07195。Lüscher の幾何的な構成が、その鞍点近似にあたる)を、この上で計算できるようにすること。
  段階は 3 つに分けられる:(1) ℝ → U(1)(3.9 節。実装済み)、(2) 有限の中心による拡大(Shiozaki–Chen, arXiv:2412.18796 の、離散的な w₂ の式。
  Pin⁺(r) → O(r)、SU(2) → SO(3)、SU(N) → PSU(N)。行列の計算だけで済み、出てくるのは Z_N の 2-cochain なので、6 節と 3.9 節の層につながる。
  このうち SU(2) → SO(3) は v0.52.0 で入れた。3.9 節の最後の小節)、
  (3) SU(N) の π₃(立方体ごとの U(1) と超立方体ごとの整数。鞍点に WZW 型の数値積分が要る。
  このうち、SU(2) の鞍点の式に入る内挿の関数と線は v0.81.0 で、鞍点の式 (49) の数値積分は v0.82.0 で入れた。
  v0.83.0 で、場に合わせた格子と外挿を加え、ξ = − の面のある場と粗い場でも、閉じた格子での和が 0 mod 2π に近づくことを見た(2⁴ の 6 つの場)。
  v0.84.0 で、鞍点での電荷(超立方体ごとの位相の和)を加え、一定の可換な磁束(2nn′)と、格子に切り取った instanton(±1)で確かめた。
  v0.85.0 で、instanton の中心を動かし、電荷の飛ぶ大きさと、そこで起こること(超立方体の位相が π を通る、立方体の loop が −1 を通る、面が −1 を通る)を調べた。
  v0.86.0 で、面が −1 を通る所を第 2 の内挿でつなぎ(向きによって、電荷は ρ に依らず 0 または 1)、立方体の loop が −1 になる所のまわりで位相が 1 回巻くことを見た。
  v0.87.0 で、立方体の中への内挿が定まらない所の一覧((54)〜(57))の各項目を作り、そのまわりで位相が巻く回数を数えた(巻く所は、すべて一覧にある。一覧のうち、g̃ の半分の u_c = +1 では巻かない)。
  v0.88.0 で、(49) を軸の入れ替えと反転で書いた 384 通りを比べた(超立方体ごとの値は取り方に依り、差は立方体ごとの項の和。閉じた格子での和は変わらない。可換な link での閉じた形)。
  v0.89.0 で、可換な link での (49) の極限を cup 積で書き(16 通りの規約の平均から、立方体ごとの項の coboundary を引いたもの)、arXiv:2406.06673 の U(1) の式 (24)〜(26) を Villain の層の関数と照合した。
  v1.0.2 で、Lüscher の構成(arXiv:2303.10977 が書き下した形)と (49) を、Python の参照実装で比べた(なめらかな場では、超立方体ごとに一致する。2π の整数倍の部分が変わる所は、位相が π を通る所とは限らない)。
  v1.0.3 で、|ν_c| が 0 になる速さと、重みと補助の変数の和を、Python の参照実装で調べた(因子と重みの形はここでの選択。位相が巻く所では、距離に比例する因子と位相の積が 1 次式になる。補助の変数を足すと、link を固定したときの電荷の分布は、鞍点での電荷が飛ぶ所を連続に通る)。
  v1.0.4 で、|ν_c| の候補の因子の積と、't Hooft 線のある格子での (49) の位相を、Python の参照実装で調べた(積と背景場の設定はここでの選択。積は、位相が巻く所で 1 次、巻かない所で 2 次の零点を持つ。可換な link では、線から離れた超立方体の位相の和が cup 積で書け、線に沿う holonomy への依存は Witten 効果の形で、cup 積の規約に依らない)。
  v1.0.5 で、ほかの形の 't Hooft 線の輪を、Python の参照実装で調べた(可換な link。線自身の場は、輪の形にも cup 積の規約にも依る項を作らない。形への依存は、線の超立方体を除いた分だけに残り、その一部は (49) の軸の順序に依る)。
  v1.0.6 で、可換でない link での 't Hooft 線の輪を、Python の参照実装で調べた(平坦な超立方体では (49) を取り方について平均し、線の超立方体には共変な項を置く。どちらもここでの選択。その和は、雑音について 1 次で、可換な link の式に戻る。証明はない)。
  v1.0.7 で、積分の区間を増やして、その小節の 2 か所を直した(24 通りの軸の順序だけの平均では足りない。holonomy を回したときの変化は、回した link の対角成分の位相の和に近づく)。
  v1.0.8 で、その小節の 1 つの文を直し、2 つの閉じた式との比較を足した(どちらも、1 次より先では、その和に合わない)。
  v1.0.9 で、その比較の根拠を足した(雑音を小さくした計算。1 つの輪と種で、KA は、その和の 2 次の項の半分ほどを与える)。
  v1.0.10 で、instanton を切り取った場の族の、鞍点での電荷が飛ぶ大きさでの Wilson 作用を、Python の参照実装で計算した(連続理論の instanton の作用に対して、中心が超立方体の中心と立方体の中心では 1 ループの数え方の 6/11 より上、面の中心では下。1 つの族の中の値で、作用の最小ではない)。
  v1.0.11 で、そのうち作用が 6/11 より下の場について、面の 2 通りの内挿と整数を v1.0.3 の重みで足したときの電荷を計算した(0 でない確率で電荷 1 を持つ。その確率は、重みの選択に強く依る)。
  v1.0.12 で、その読み方を直した(ここで選んだ、決まった数の重みでは、整数を足すと、作用 0 の何もない場も電荷 1 を持ちうる。足した電荷については、6/11 と比べる数え方で何が言えるかは、重みが結合定数にどう依るかで決まる)。
  v1.0.13 で、その表の列の定義を書いた(どの列も、立方体の角度を鞍点に置き、4 つの整数だけを足した値で、ほかの変数を全部足した確率ではない。λ = 5 の列を確率の下の端とした v1.0.11 と v1.0.12 の文は、取り下げた)。
  v1.0.14 で、ρ = 0.59 で全部を足した値を入れた(W₃ を v1.0.3 の小節のまま使えば、P(Q = 1) は、c = 1 で、何もない場の値の 1.05 倍で(c = 0.001、λ = 5 では 1.08 倍。v1.0.15 で c を書いた)、電荷 1 は、場の内挿からではなく、どこかの整数 1 つから来る)。
  |ν_c| と重みの関数、配位の生成、θ 項と 't Hooft 線の関数と証明は、まだない。3.9 節の最後の 18 の小節)。
  先に、U(1) の側で Xu–Chen の格子 Chern–Simons–Maxwell 理論(arXiv:2410.11034、arXiv:2601.04318)の式との照合を、テストとして実行する
  (Reidemeister torsion、Gauss–Milgram の和、作用とゲージ変換、T³ の分配関数と基底状態の縮退 |k|、Chen–Tata(arXiv:2106.05274)の Grassmann 積分との一致は、3.9 節の最後にある)
- 非可逆な対称性:fusion 圏の F・R 記号を厳密に扱う層

operad の側の候補:

- arity 4 のホモトピー:Cartan 公式、∪₁ の結合性のずれ、Steenrod 平方の関係式(Sq¹Sq^(2m) = Sq^(2m+1) だけは 5 節の式として入っている)
- Pontryagin 平方や高次 cup 積を含む作用のゲージ変分を、E∞ の演算で系統的に書くこと
- K(A, 2) の 4-cocycle と bar 構成 B² の cocycle (w, c) を cochain として比べること(Eilenberg–MacLane の比較写像)
- surjection operad の、単体的 cochain への作用(arity 3 以上。単体の上では Hirsch のホモトピーが 0 になること)
- 両側 bar 構成 B(Σⁿ, Cₙ, X) そのもの(単体的な対象として)。Dyer–Lashof 作用素を cochain や鎖の上の演算として実装すること(次元の一致は n = 2、Z₂ 係数で確認済み)。奇素数と n ≥ 3 の場合
- Koszul 双対の計算(関係式の直交補空間)と operad の bar 構成
- parenthesized braids の operad(E₂ の基本亜群)を作り、braided な圏がその代数であることを一般の arity で確かめること

## 8. 開発の進め方

- 各段階の到達判定を `Tests/*.wlt` の `VerificationTest` にする。
- `wolframscript -file Scripts/RunTests.wls` で全テストを回す。引数にファイル名(`Gauge` など)を
  渡すと、その層だけを回す。
- 符号や規約が関わる公式は、先に `reference/*.py` の参照実装で確かめてから
  Wolfram Language に移す。
- `Examples/*.nb` は入口のノートブック(`Operadica-Tour.nb` が全体の案内、`ZnAnyons.nb` が最小の例)。
  層ごとの例は `NonAbelian.nb`、`ChernSimonsMaxwell.nb`、`Villain.nb`、`Operads.nb`(operad の側)、`Bridge.nb`(橋の 2 つの層)にある。
  `wolframscript -file Scripts/RunExamples.wls` は、ノートブックの入力セルをカーネルだけで上から順に評価し、
  メッセージを出したセルを報告する。描画はしないので、図の見た目はノートブックを開いて確かめる。
- 英語の文書の置き場所(v0.90.0 から):`README.md` は入口(層の一覧、どの層を使うか、テスト、構成)。各層の関数の説明と例は `docs/guide/*.md`(v0.89.0 までは README にあった文を、そのまま移したもの)、
  参照実装の一覧は `reference/README.md`、版ごとの変更は `CHANGELOG.md`。新しい関数の説明は、その層の `docs/guide/` のファイルに書く。
  `docs/DESIGN.md`(v0.93.10 から)は、設計の短い概観(目的、層と依存関係、方針、確かめ方、分かっている限界)で、この文書の訳ではない。層や依存を変える版、4 節と 8 節の確かめ方を変える版、概観の冒頭の数(層、公開の記号、テスト、参照実装)が変わる版では、概観も合わせて直す。
- 公開している名前(v0.93.0 から):各層の context にある記号の名前は、`Tests/Operadica.wlt` のテスト `Operadica-public-symbols` の一覧(387 個。どれも usage を持つ)と同じでなければならない。
  公開の関数を足す・消す・名前を変えるときは、この一覧も変える。内部の補助関数は、``Begin["`Private`"]`` の後で初めて現れるようにする(前に現れると、公開の context に入る)。
- usage の書き方(2026-12-23 に利用者が選んだ):usage には、呼び出しの形、返り値、それを定める式と規約、精度の注意、`$Failed` の条件を書く(`?関数名` で読める説明は usage だけなので、式と規約は残す)。
  その関数で調べた結果(値、極限、読み方)と計算法は、その層の `docs/guide/` のファイルに書く。
- guide のコード例(v0.93.5 から):実行できる入力は、`wolfram` と書いた fence(バッククォート 3 つの行)で始まるブロックに書く。`Scripts/RunGuides.wls` が、guide ごとに別の context で、上から順に評価して、メッセージの出たブロックを報告する(コメントに書いた値とは比べない)。
  式だけを書くブロックと、場を定義していない例(そのままでは評価できないもの)には `wolfram` を付けない(評価されない)。
  `RunGuides.wls` は、メッセージの出たブロックを報告し、コメントに書いた値と結果を比べる(値は v0.93.7 から。下の規則)。値を書いていない式については、評価されたことも確かめない:定義していない名前や、前の例が残した変数を使った例は、値のコメントがなければ ok になる(v0.93.5 の最初の実行で分かった)。guide を書き換えたら、定義より前に使っている名前がないことを静的に確かめる。
  値の規則(`RunGuides.wls` と `RunExamples.wls` に同じ定義がある):式の後の最初のコメント(同じ行か、次の式までの行)が値で始まるとき、その式の結果がその値であること。値とみなすのは、数字、括弧、演算の記号、文字列、`True`、`False`、`Infinity`、`Pi`、`I`、`$Failed` だけで書けて、コメントの終わりか `:`、`;`、`,`、`. `、` to rounding` の前で終わる、いちばん長い書き出し。
  数は、書いてある最後の桁の 0.6 までの違いを許す(小数点以下の桁がいちばん少ない数に合わせる。`4.` は有効 6 桁とみなす)。実部と虚部は別々に比べ、有効 9 桁より先は比べない。小数点のない値は同じであること(結果が機械数のときは 10^-9 まで)。v0.93.7 では下限が絶対値の 10^-9 だったので、小数点以下 9 桁以上を書いた 3 つの値で、最後の桁の違いが見つからなかった(v0.93.8 で直した)。語で始まるコメント、記号を含む値(`fa[…]`、`LBasis[…]`)、結果が Null の式(`;` で終わる)は比べない。値を確かめさせたいコメントは、値から書き始める。
- 例のノートブック(`Examples/`。v0.93.6 から):本文に書く値は、テストが確かめている式と値にする。`RunExamples.wls` はすべてのノートブックを 1 つのカーネルの同じ context で順に評価するので、新しいノートブックが代入・定義する名前は、ほかのノートブックに出てくる名前と重ねない(`dims` は例外:どのノートブックも使う前に代入している)。
  `RunExamples.wls` は、入力セルの直後の Text のセルが値で始まるとき、その入力セルの最後の式の結果と比べる(v0.93.7 から。上の値の規則)。新しいノートブックの本文は、値から書き始める。
- 名前(2026-12-23 に利用者が決めた):次の 4 点は、いまのまま変えない。`ModifiedVillainCS`(Gauge の層)と `VillainChernSimons`(Villain の層)の並立。Villain の層にある接頭辞のない関数(`WilsonLoopAngles`、`PolyakovLoopAngles`、`LinkPathAngle`、`UniformFluxLinks`、`RectangleSurface`)。
  層を移したテストの TestID(`Villain-chern-simons-maxwell-…`)。NonAbelian の層の中の、面の holonomy の積の 2 通りの順序。
- 版(v1.0.0 から。2026-12-23 に利用者が決めた):公開している関数の名前、引数、usage に書いた規約は、第 1 位が同じ版の間では変えない。互換でない変更は第 1 位、関数の追加は第 2 位、直しと文書の変更は第 3 位を上げる。新しい関数(SU(2) の内挿と鞍点など)も、この約束に入る(変えるときに版を上げる)。研究が終わったという意味ではない。README の「Versions」に同じ内容を書いた。
- 役割分担:目的と方針は著者が決める。`Kernel/` と `Scripts/` のコード、テスト、Python の参照実装、文書は、
  Claude(Anthropic)が著者との対話の中で書く。Wolfram Language でのテストの実行とコミットは、著者の環境で
  Claude Code が行い、全テストが通ってからコミットする。著者は `Examples/` のノートブックで結果を確かめる。

## 9. 検証状況

### Wolfram Language での実行

- v0.2.0:`wolframscript -file Scripts/RunTests.wls` で 134/134 が通過(2026-11-22、利用者の環境)。
  単独の層のロードと、8 層すべてのロードも確認済み。
- v0.3.0:`wolframscript -file Scripts/RunTests.wls` で 156/156 が通過(2026-11-22、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、10 層すべてのロードも確認済み。`Graded`、`AInfinity`、braid 群の作用を含む。
- v0.4.0:`wolframscript -file Scripts/RunTests.wls` で 188/188 が通過(2026-11-22、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、11 層すべてのロードも確認済み。`Presented`、k 個の立方体の脈体、Hirsch 公式の欠損を含む。
- v0.5.0:`wolframscript -file Scripts/RunTests.wls` で 222/222 が通過(2026-11-22、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、13 層すべてのロードも確認済み。`BarrattEccles`、`EInfinity`、`LocalOperation` を含む。
- v0.6.0:`wolframscript -file Scripts/RunTests.wls` で 258/258 が通過(2026-11-22、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、14 層すべてのロードも確認済み。`BarConstruction`、`SmithInvariants`、`ChainHomology`、橋の delooping の主張を含む。
- v0.7.0:`wolframscript -file Scripts/RunTests.wls` で 281/281 が通過(2026-11-22、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、15 層すべてのロードも確認済み。`Simplicial`、`IntegerKernel`、`EilenbergMacLaneCycles`、`CharacteristicCocycleQ`、`CharacteristicClassOrder`、橋の格子作用の主張を含む。
- v0.8.0:`wolframscript -file Scripts/RunTests.wls` で 288/288 が通過(2026-11-22、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、15 層すべてのロードも確認済み。`OperadCharacter`、`FreeAlgebraDimensions`、`FreeLieDimensions`、`LoopSuspensionDimensions`、`ApproximationTheoremQ` を含む。
- v0.8.1:`wolframscript -file Scripts/RunTests.wls` で 289/289 が通過(2026-11-22、Wolfram Language 15.0.1、利用者の環境)。
  `Scripts/RunExamples.wls` で `Examples/` の 2 つのノートブックの入力セルがメッセージなしで評価されることも確認済み。`ModularQ` の修正を含む。
- v0.9.0:`wolframscript -file Scripts/RunTests.wls` で 298/298 が通過(2026-11-22、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、16 層すべてのロードも確認済み。`Loops`(little cubes のループ空間への作用、近似写像)を含む。
- v0.10.0:`wolframscript -file Scripts/RunTests.wls` で 308/308 が通過(2026-11-22、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、16 層すべてのロードも確認済み。`PathBraid`、`SwapHomotopy`、`BraidPathPhase`、`PathBraidingPhase`、`BlockBraidingQ`、`HexagonFromPathsQ`、`SymmetricFromPathsQ` を含む。
- v0.11.0:`wolframscript -file Scripts/RunTests.wls` で 315/315 が通過(2026-11-22、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、16 層すべてのロードも確認済み。`SteenrodSquare` の拡張、`SteenrodWeight`、`SteenrodBocksteinQ`、`SteenrodFermionQ` を含む。
- v0.12.0:`wolframscript -file Scripts/RunTests.wls` で 322/322 が通過(2026-11-22、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、16 層すべてのロードも確認済み。`ModularBetti`、`BarrattEcclesOrbitHomology`、`BraidGroupHomology`、`BraidGroupCohomology`、`KudoArakiDimensions`、`ApproximationTheoremModTwoQ` を含む。
- v0.13.0:`wolframscript -file Scripts/RunTests.wls` で 327/327 が通過(2026-11-22、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`Villain` の層(`VillainField`、`DeligneProduct`、`VillainChernSimons`)と、橋の `FlatVillainField`、`ChernSimonsWeight`、`ChernSimonsDijkgraafWittenQ` を含む。
- v0.14.0:`wolframscript -file Scripts/RunTests.wls` で 331/331 が通過(2026-11-23、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`DeligneSwapGauge`、`DeligneSwapDefect`、`VillainThetaTerm`、`VillainWittenTerm` を含む。
- v0.15.0:`wolframscript -file Scripts/RunTests.wls` で 336/336 が通過(2026-11-23、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`DifferentialCochain`、`DifferentialCoboundary`、`DifferentialProduct`、`DifferentialSwapHomotopy`、`VillainDifferentialCochain`、`ChernSimonsZeroModeCount`、`StaggeredMomentumCount` を含む。
- v0.16.0:`wolframscript -file Scripts/RunTests.wls` で 337/337 が通過(2026-11-23、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`ChernSimonsAnyons`、`ChernSimonsSpinSplitQ`、`ChernSimonsFermionCondensationQ` を含む。
- v0.17.0:`wolframscript -file Scripts/RunTests.wls` で 339/339 が通過(2026-11-23、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`CochainLinearSolve` を含む。
- v0.18.0:`wolframscript -file Scripts/RunTests.wls` で 344/344 が通過(2026-11-23、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`THooftFlux`、`ChernSimonsLargeGaugeAnomaly`、`SpinStructureSign` を含む。
- v0.19.0:`wolframscript -file Scripts/RunTests.wls` で 346/346 が通過(2026-11-23、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`SpinStructureHolonomy` を含む。
- v0.20.0:`wolframscript -file Scripts/RunTests.wls` で 349/349 が通過(2026-11-23、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`VillainPatchPrimitive`、`CechDeRhamConnection`、`CechDeRhamTransition`、`CechDeRhamChern`、`CechDeRhamCocycleQ`、`CechDeRhamChernNumbers`、`ChernSimonsOneFormAnomalyQ` を含む。
- v0.21.0:`wolframscript -file Scripts/RunTests.wls` で 352/352 が通過(2026-11-23、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`CechDeRhamTriple`、`CechDeRhamFundamentalCycle`、`CechDeRhamStarIntegral`、`CechDeRhamGaugeTransform` を含む。
- v0.22.0:`wolframscript -file Scripts/RunTests.wls` で 353/353 が通過(2026-11-23、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`GuWenGrassmannSign` を含む。
- v0.23.0:`wolframscript -file Scripts/RunTests.wls` で 354/354 が通過(2026-11-23、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`CechDeRhamLargeGauge`、`CechDeRhamAnomaly` を含む。
- v0.24.0:`wolframscript -file Scripts/RunTests.wls` で 356/356 が通過(2026-11-23、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`VillainFramedWilsonLoop` を含む。
- v0.25.0:`wolframscript -file Scripts/RunTests.wls` で 357/357 が通過(2026-11-23、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`CechDeRhamSpinStructureSign`、`CechDeRhamCupOnePairing` を含む。
- v0.26.0:`wolframscript -file Scripts/RunTests.wls` で 358/358 が通過(2026-11-23、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`CechDeRhamGrassmannSign` を含む。
- v0.27.0:`wolframscript -file Scripts/RunTests.wls` で 361/361 が通過(2026-11-30、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`LatticeDBCycle`、`LatticeDBStarIntegral`、`CechDeRhamHalfIntegral` を含む。
- v0.28.0:`wolframscript -file Scripts/RunTests.wls` で 364/364 が通過(2026-11-30、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`VillainFromLinks`、`VillainAdmissibleQ`、`VillainMonopoles`、`UniformFluxLinks`、`VillainChernSimonsPhase` を含む。
- v0.29.0:`wolframscript -file Scripts/RunTests.wls` で 370/370 が通過(2026-11-30、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`CochainArray`、`ArrayCochain` と、`VillainFromLinks`・`VillainAdmissibleQ`・`VillainMonopoles` の配列の形を含む。
- v0.30.0:`wolframscript -file Scripts/RunTests.wls` で 374/374 が通過(2026-11-30、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`LinkPathAngle`、`WilsonLoopAngles`、`WilsonLoopAverage`、`PolyakovLoopAngles`、`ArrayCochainQ` を含む。
- v0.31.0:`wolframscript -file Scripts/RunTests.wls` で 377/377 が通過(2026-11-30、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`VillainWeight`、`VillainCharacter`、`ZNVillainWeights`、`ZNDualWeights`、`ZNPartitionFunction`、`ZNClosedCochainSum`、`ZNDualityQ` を含む。
- v0.32.0:`wolframscript -file Scripts/RunTests.wls` で 379/379 が通過(2026-11-30、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`VillainSelfEnergy`、`VillainFluxFactor`、`VillainExpectation`、`RectangleSurface`、`VillainWilsonLoopExpectation` を含む。
- v0.33.0:`wolframscript -file Scripts/RunTests.wls` で 382/382 が通過(2026-11-30、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`TorusSpanningTreeCount`、`CoboundaryLatticeDeterminant`、`VillainPartitionFunction`、`VillainDualCoupling`、`VillainDualityFactor`、`VillainMonopoleEnergy`、`VillainSectorWeight` を含む。
- v0.34.0:`wolframscript -file Scripts/RunTests.wls` で 384/384 が通過(2026-11-30、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`VillainMonopoleFlux`、`VillainSectorExpectation`、`VillainMonopoleGasExpectation`、`VillainMonopolePairs`、`VillainMonopoleField` を含む。
- v0.35.0:`wolframscript -file Scripts/RunTests.wls` で 386/386 が通過(2026-12-01、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`Method -> "Fourier"`(8 つの関数)と `VillainLogPartitionFunction` を含む。
- v0.36.0:`wolframscript -file Scripts/RunTests.wls` で 387/387 が通過(2026-12-01、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`Method -> "Translations"` と `VillainMonopoleShapes` を含む。
- v0.37.0:`wolframscript -file Scripts/RunTests.wls` で 388/388 が通過(2026-12-01、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`VillainMonopolePairExpectation` を含む。
- v0.38.0:`wolframscript -file Scripts/RunTests.wls` で 391/391 が通過(2026-12-01、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`VillainDualCochain`、`VillainTHooftExpectation` を含む。
- v0.39.0:`wolframscript -file Scripts/RunTests.wls` で 393/393 が通過(2026-12-01、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`VillainThetaFactor`、`VillainThetaDualCoupling`、`VillainThetaExpectation` を含む。
- v0.40.0:`wolframscript -file Scripts/RunTests.wls` で 395/395 が通過(2026-12-01、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`VillainWittenSurface`、`VillainDyonExpectation` を含む。
- v0.41.0:`wolframscript -file Scripts/RunTests.wls` で 397/397 が通過(2026-12-01、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`CoboundaryPseudoDeterminant`、`TorusReidemeisterTorsion`、`GaussMilgramSum` を含む。
- v0.42.0:`wolframscript -file Scripts/RunTests.wls` で 398/398 が通過(2026-12-01、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`ChenTataGrassmannSign` を含む。
- v0.42.1:`wolframscript -file Scripts/RunTests.wls` で 399/399 が通過(2026-12-01、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。テスト `Villain-xu-chen-action` を含む(関数の追加はない)。
- v0.43.0:`wolframscript -file Scripts/RunTests.wls` で 400/400 が通過(2026-12-01、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`ChernSimonsMaxwellLogPartitionFunction`、`ChernSimonsMaxwellDegeneracy` を含む。
- v0.44.0:`wolframscript -file Scripts/RunTests.wls` で 402/402 が通過(2026-12-01、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`ChenFermionSign` と、奇数 level の `ChernSimonsMaxwellLogPartitionFunction` を含む。
- v0.45.0:`wolframscript -file Scripts/RunTests.wls` で 403/403 が通過(2026-12-01、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`ChernSimonsMaxwellWilsonLoop` を含む。
- v0.46.0:`wolframscript -file Scripts/RunTests.wls` で 405/405 が通過(2026-12-01、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`DisplacedLinkingNumber` を含む。
- v0.47.0:`wolframscript -file Scripts/RunTests.wls` で 406/406 が通過(2026-12-01、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。cup 積の規約を選ぶ `ChernSimonsMaxwellWilsonLoop` の 5 引数の形を含む。
  整数値の `PeriodicCochain` を配列に直す近道で、Villain-displaced-linking-number は 2.52 秒から 0.029 秒になった。
- v0.48.0:`wolframscript -file Scripts/RunTests.wls` で 407/407 が通過(2026-12-01、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`ChernSimonsMaxwellInversePropagator`、`ChernSimonsMaxwellDecayFactor` を含む。
- v0.49.0:`wolframscript -file Scripts/RunTests.wls` で 408/408 が通過(2026-12-01、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`ChernSimonsMaxwellEdgeMode` を含む。
- v0.50.0:`wolframscript -file Scripts/RunTests.wls` で 409/409 が通過(2026-12-01、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`ChernSimonsMaxwellEdgePhase` を含む。
- v0.51.0:`wolframscript -file Scripts/RunTests.wls` で 410/410 が通過(2026-12-01、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`ChernSimonsMaxwellBulkRoot` を含む。
- v0.52.0:`wolframscript -file Scripts/RunTests.wls` で 411/411 が通過(2026-12-01、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`SO3SpinLift`、`SO3CenterFlux` を含む。
- v0.53.0:`wolframscript -file Scripts/RunTests.wls` で 412/412 が通過(2026-12-01、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`SUNCenterFlux` を含む。
- v0.54.0:`wolframscript -file Scripts/RunTests.wls` で 413/413 が通過(2026-12-01、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、17 層すべてのロードも確認済み。`PinLift`、`StiefelWhitneyFlux` を含む。
- v0.55.0:`wolframscript -file Scripts/RunTests.wls` で 413/413 が通過(2026-12-01、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。非可換の関数 5 つとテスト 3 件を、新しい層 ``Operadica`NonAbelian` `` に移した。
- v0.56.0:`wolframscript -file Scripts/RunTests.wls` で 413/413 が通過(2026-12-02、Wolfram Language 15.0.1、利用者の環境)。
  `Templates/` の 5 つのノートブックを `Scripts/RunExamples.wls` で実行した(01-LatticeAction 15/16、02-BackgroundAnomaly 12/13、03-ExactExpectation 11/12、04-LinkConfiguration 10/11、05-PaperCrosscheck 7/8、どれも 1 skipped)。`Scripts/ExtractTemplates.wls check` で .nb と .wl に差はない。
- v0.57.0:`wolframscript -file Scripts/RunTests.wls` で 413/413 が通過(2026-12-02、Wolfram Language 15.0.1、利用者の環境)。
  文書だけの変更(4 節を「検証の強さと独立性」にし、照合の記録の表を置いた。`docs/DISCREPANCIES.md` を新しく作った)。
- v0.58.0:`wolframscript -file Scripts/RunTests.wls` で 416/416 が通過(2026-12-02、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。`PlaquetteAngle`、`StiefelWhitneyAdmissibleQ`、`CenterMonopoles`、`BocksteinCochain` を含む。
- v0.59.0:`wolframscript -file Scripts/RunTests.wls` で 417/417 が通過(2026-12-02、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。`WhitneySumLift`、`LiftedFlux` を含む。
- v0.60.0:`wolframscript -file Scripts/RunTests.wls` で 419/419 が通過(2026-12-02、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。`SimplexLiftedFlux`、`SimplexStiefelWhitneyFlux` を含む。
- v0.61.0:`wolframscript -file Scripts/RunTests.wls` で 421/421 が通過(2026-12-02、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。テスト `NonAbelian-surface-rp2`、`NonAbelian-surface-torus` を含む(Kernel の変更はない)。
- v0.62.0:`wolframscript -file Scripts/RunTests.wls` で 424/424 が通過(2026-12-02、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。`OccupiedFrame`、`OverlapLink`、`BandLinks` を含む。
- v0.63.0:`wolframscript -file Scripts/RunTests.wls` で 428/428 が通過(2026-12-02、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。`DisplacedCup`、`CupHomotopy`、`InterpolatedCup` を含む。
- v0.64.0:`wolframscript -file Scripts/RunTests.wls` で 430/430 が通過(2026-12-02、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。テスト `NonAbelian-projector-sphere`、`NonAbelian-projector-projective-plane` を含む(Kernel の変更はない)。
- v0.65.0:`wolframscript -file Scripts/RunTests.wls` で 432/432 が通過(2026-12-03、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。テスト `NonAbelian-geodesic-transport`、`NonAbelian-geodesic-area` を含む(Kernel の変更はない)。
- v0.66.0:`wolframscript -file Scripts/RunTests.wls` で 433/433 が通過(2026-12-03、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。テスト `NonAbelian-band-mesh` を含む(Kernel の変更はない)。
- v0.67.0:`wolframscript -file Scripts/RunTests.wls` で 435/435 が通過(2026-12-03、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。テスト `Villain-band-chern-number`、`NonAbelian-band-shifted-mesh` を含む(Kernel の変更はない)。
- v0.68.0:`wolframscript -file Scripts/RunTests.wls` で 435/435 が通過(2026-12-03、Wolfram Language 15.0.1、利用者の環境)。
  参照実装 `reference/cslayer_reference.py` と文書だけの変更(テストの追加と Kernel の変更はない)。参照実装も利用者の環境で実行し、ALL CHECKS PASSED。
- v0.69.0:`wolframscript -file Scripts/RunTests.wls` で 437/437 が通過(2026-12-03、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。テスト `Lattice-cup-homotopy-field-strength`、`Villain-chern-simons-maxwell-quadrants` を含む(Kernel の変更はない)。
- v0.70.0:`wolframscript -file Scripts/RunTests.wls` で 439/439 が通過(2026-12-04、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。`ChernSimonsMaxwellFramingWeights` と、テスト `Villain-chern-simons-maxwell-framing-identity`、`Villain-chern-simons-maxwell-framing-weights` を含む。
- v0.71.0:`wolframscript -file Scripts/RunTests.wls` で 439/439 が通過(2026-12-06、Wolfram Language 15.0.1、利用者の環境)。
  参照実装 `reference/csflow_reference.py`、`reference/csramp_reference.py`、`reference/cstwist_reference.py` と文書だけの変更(テストの追加と Kernel の変更はない)。参照実装も利用者の環境で実行し、ALL CHECKS PASSED。
- v0.72.0:`wolframscript -file Scripts/RunTests.wls` で 441/441 が通過(2026-12-06、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。`ChernSimonsMaxwellKernel`、`ChernSimonsMaxwellWilsonLoop` の位置空間の形と、テスト `Villain-chern-simons-maxwell-kernel`、`Villain-chern-simons-maxwell-position-space` を含む。
- v0.73.0:`wolframscript -file Scripts/RunTests.wls` で 441/441 が通過(2026-12-07、Wolfram Language 15.0.1、利用者の環境)。
  参照実装 `reference/csadiabatic_reference.py` と文書だけの変更(テストの追加と Kernel の変更はない)。参照実装も利用者の環境で実行し、ALL CHECKS PASSED。
- v0.74.0:`wolframscript -file Scripts/RunTests.wls` で 443/443 が通過(2026-12-07、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。`ChernSimonsMaxwellSlowChangeRate` と、テスト `Villain-chern-simons-maxwell-slow-change-rate`、`Villain-chern-simons-maxwell-slow-change-overlap` を含む。
- v0.75.0:`wolframscript -file Scripts/RunTests.wls` で 445/445 が通過(2026-12-12、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。`ChernSimonsMaxwellLayerPhases` と、テスト `Villain-chern-simons-maxwell-layer-phases`、`Villain-chern-simons-maxwell-layer-position` を含む。
- v0.76.0:`wolframscript -file Scripts/RunTests.wls` で 447/447 が通過(2026-12-12、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。`ChernSimonsMaxwellLayerPhases` の 5 引数の形と、テスト `Villain-chern-simons-maxwell-profile-phases`、`Villain-chern-simons-maxwell-profile-position` を含む。
- v0.77.0:`wolframscript -file Scripts/RunTests.wls` で 449/449 が通過(2026-12-12、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。`ChernSimonsMaxwellCyclePhases` と、テスト `Villain-chern-simons-maxwell-cycle-phases`、`Villain-chern-simons-maxwell-cycle-position` を含む。
- v0.78.0:`wolframscript -file Scripts/RunTests.wls` で 450/450 が通過(2026-12-12、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。`ChernSimonsMaxwellCyclePhases` の {T, n, -1} の形と、テスト `Villain-chern-simons-maxwell-cycle-sense` を含む。
- v0.79.0:`wolframscript -file Scripts/RunTests.wls` で 451/451 が通過(2026-12-12、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。`ChernSimonsMaxwellSlowChangePhases` と、テスト `Villain-chern-simons-maxwell-slow-change-phases` を含む。
- v0.80.0:`wolframscript -file Scripts/RunTests.wls` で 452/452 が通過(2026-12-12、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。`ChernSimonsMaxwellHalfPlaneFlux` と、テスト `Villain-chern-simons-maxwell-half-plane-flux` を含む。
- v0.81.0:`wolframscript -file Scripts/RunTests.wls` で 455/455 が通過(2026-12-12、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。`SU2PlaquetteInterpolation` など 6 つの関数と、テスト `NonAbelian-su2-plaquette-interpolation`、`NonAbelian-su2-cube-interpolation`、`NonAbelian-su2-interpolated-lines` を含む。
- v0.82.0:`wolframscript -file Scripts/RunTests.wls` で 457/457 が通過(2026-12-13、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。`SU2SaddleTerms`、`SU2SaddlePhase` と、テスト `NonAbelian-su2-saddle-abelian`、`NonAbelian-su2-saddle-terms` を含む。
- v0.83.0:`wolframscript -file Scripts/RunTests.wls` で 459/459 が通過(2026-12-13、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。`SU2SaddleGrid`、`SU2SaddleExtrapolation`、`SU2SaddleTerms` と `SU2SaddlePhase` の格子を渡す形と、テスト `NonAbelian-su2-saddle-grid`、`NonAbelian-su2-saddle-extrapolation` を含む。
- v0.84.0:`wolframscript -file Scripts/RunTests.wls` で 460/460 が通過(2026-12-20、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。`SU2SaddleCharge` と、テスト `NonAbelian-su2-saddle-charge` を含む。
- v0.85.0:`wolframscript -file Scripts/RunTests.wls` で 463/463 が通過(2026-12-20、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。`SU2InstantonLinks` と、テスト `NonAbelian-su2-instanton-links`、`NonAbelian-su2-instanton-phases`、`NonAbelian-su2-instanton-charge` を含む。
- v0.86.0:`wolframscript -file Scripts/RunTests.wls` で 464/464 が通過(2026-12-20、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。テスト `NonAbelian-su2-instanton-second-way` を含む(Kernel の変更は、先頭のコメントだけ)。
- v0.87.0:`wolframscript -file Scripts/RunTests.wls` で 465/465 が通過(2026-12-21、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。テスト `NonAbelian-su2-cube-singular-places` を含む(Kernel の変更は、先頭のコメントだけ)。
- v0.88.0:`wolframscript -file Scripts/RunTests.wls` で 466/466 が通過(2026-12-22、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。テスト `NonAbelian-su2-saddle-direction-lists` を含む(Kernel の変更は、usage の文と先頭のコメントだけ)。
- v0.89.0:`wolframscript -file Scripts/RunTests.wls` で 468/468 が通過(2026-12-22、Wolfram Language 15.0.1、利用者の環境)。
  単独の層のロードと、18 層すべてのロードも確認済み。テスト `Villain-Chen-abelian-instanton-number`、`NonAbelian-su2-abelian-cup-product` を含む(Kernel の変更は、先頭のコメントだけ)。
- v0.90.0 は文書の整理だけで、Kernel とテストの変更はない(合計 468、層は 18 のまま):README のうち各層の説明を、文面を変えずに `docs/guide/` の 7 つのファイルに移し、Python の参照実装の一覧を `reference/README.md` に移した。`CHANGELOG.md`(版ごとのコミットのメッセージ)を足した。`wolframscript -file Scripts/RunTests.wls` で 468/468 が通過(2026-12-22、Wolfram Language 15.0.1、利用者の環境)。
- v0.91.0 で、Chern–Simons–Maxwell の関数 16 個とテスト 26 件を、中身を変えずに新しい層 ``Operadica`ChernSimonsMaxwell` `` に移した(合計は 468 のまま。Villain は 94 → 68、ChernSimonsMaxwell は 26。層は 18 → 19)。`wolframscript -file Scripts/RunTests.wls` で 468/468 が通過(2026-12-22、Wolfram Language 15.0.1、利用者の環境)。
- v0.92.0 で加えたテスト 4 件(`Operadica-layers`(新しいファイル `Tests/Operadica.wlt`)、`Trees-plot`、`LittleCubes-generic-and-equality`、`AInfinity-associahedron-faces`。これで、公開している 387 個の記号のすべてが、どれかのテストに現れる。合計 472、層は 19。Kernel の変更はない)。
  レポジトリの直下にあった、この文書の写し `Operadica-design.md` を消した。`Scripts/RunTests.wls` の、ファイル名の表示の幅を 20 字から 26 字にした。参照実装 12 本の docstring の層の名前を、いまの層に合わせた。`wolframscript -file Scripts/RunTests.wls` で 472/472 が通過(2026-12-22、Wolfram Language 15.0.1、利用者の環境)。
- v0.93.0 で加えたテスト 1 件(`Operadica-public-symbols`:各層の context にある記号の名前が、テストに書いた一覧と同じ。387 個。v0.92.0 のときに、数が usage のある記号の数と同じで、どれも usage を持つことを Wolfram Language で確かめてある)。README の導入の 1 文を、いまの内容に合わせた。合計 473、層は 19。Kernel の変更はない。`wolframscript -file Scripts/RunTests.wls` で 473/473 が通過(2026-12-22、Wolfram Language 15.0.1、利用者の環境)。
- v0.93.1 は usage の整理の 1 回め(関数の定義とテストの変更はない。合計 473、層は 19):長い usage 3 つから、その関数で調べた結果と計算法の文を外し、関数の説明(呼び出しの形、返り値、規約と式、精度の注意、`$Failed` の条件)だけにした。`ChernSimonsMaxwellCyclePhases` 2240 → 1414 字、`SU2SaddleTerms` 2065 → 1766 字、`SU2InstantonLinks` 2009 → 1520 字。削除と、guide を指す最後の 1 文だけで、残した文は変えていない。外した文の内容は `docs/guide/chern-simons.md` と `docs/guide/nonabelian.md` にある(`SU2SaddleTerms` の計算法の 2 文は guide になかったので、`docs/guide/nonabelian.md` に 1 段落として移した)。`wolframscript -file Scripts/RunTests.wls` で 473/473 が通過(2026-12-22、Wolfram Language 15.0.1、利用者の環境)。
- v0.93.2 は usage の整理の 2 回め(関数の定義、テスト、guide の変更はない。合計 473、層は 19):1000 字を超える残りの 25 個を、上の 8 節の書き方で読んだ。8 個から、結果と計算法の文を外した(字数:`ChernSimonsMaxwellLayerPhases` 1909 → 1158、`ChernSimonsMaxwellWilsonLoop` 1808 → 1715、`ChernSimonsMaxwellKernel` 1453 → 1342、`DisplacedLinkingNumber` 1095 → 840、`SU2SaddleCharge` 1549 → 1106、`SU2SaddleExtrapolation` 1373 → 1135、`SU2SaddlePhase` 1293 → 1185、`StiefelWhitneyAdmissibleQ` 1021 → 742)。削除と、guide を指す最後の 1 文だけで、残した文は変えていない。外した文の内容は、どれも `docs/guide/chern-simons.md` か `docs/guide/nonabelian.md` にある(1 つずつ確かめた。guide にない文は usage に残した)。残りの 17 個(Villain の層の 6 個を含む)は、定義の式と規約、恒等式なので、そのままにした(`ChernSimonsMaxwellSlowChangeRate` の極限の 1 文は、guide を指す文に替えても短くならないので残した)。`wolframscript -file Scripts/RunTests.wls` で 473/473 が通過(2026-12-23、Wolfram Language 15.0.1、利用者の環境)。
- v0.93.3 は usage の整理の 3 回め(関数の定義とテストの変更はない。合計 473、層は 19):600〜1000 字の 61 個を、8 節の書き方で読んだ。3 個から、結果の文を外した(字数:`ChernSimonsMaxwellSlowChangePhases` 972 → 751、`ChernSimonsMaxwellEdgePhase` 937 → 763、`ChernSimonsMaxwellBulkRoot` 730 → 626)。外した内容は `docs/guide/chern-simons.md` にある。残りの 58 個は、定義の式、規約、恒等式で、そのままにした(結果や計算法の短い断片(100〜160 字)が 6 個にあるが、guide を指す文に替えても短くならないので残した)。v0.93.2 で `SU2SaddleCharge` の usage から外した 2 つの値(大きさ 0.3、0.7 の instanton での 0.00002、0.002)は、guide には「大きさ 0.90 までは 0.01 未満」とまとめた形でしか残っていなかった(Code の指摘)。`docs/guide/nonabelian.md` に戻した。`wolframscript -file Scripts/RunTests.wls` で 473/473 が通過(2026-12-23、Wolfram Language 15.0.1、利用者の環境)。
- v0.93.4 は guide の整理の 1 回め(Kernel とテストの変更はない。合計 473、層は 19):題のほかに見出しのなかった長い 3 つの guide に、見出しを 46 個足した(`docs/guide/chern-simons.md` 13、`nonabelian.md` 17、`villain.md` 16)。どの見出しも、もとからある段落の前に置いた。本文は 1 字も変えていない(見出しの行と、その次の空行を除くと、もとのファイルと同じ)。太字の小見出しで始まる段落は、そのまま残した。v0.93.3 の実行の記録について:Code は `Scripts/RunTests.wls` に層の名前を渡して 3 つのカーネルに分けて実行した(合計は同じ 473。どのファイルも 1 回ずつ)。`wolframscript -file Scripts/RunTests.wls` で 473/473 が通過(2026-12-23、Wolfram Language 15.0.1、利用者の環境。層の名前を渡して 3 つのカーネルに分けて実行)。
- v0.93.5 で加えたもの(Kernel とテストの変更はない。合計 473、層は 19):`Scripts/RunGuides.wls`(guide のコード例 71 個(bridge 9、categories 2、chern-simons 9、lattice 8、nonabelian 11、operads 7、villain 25)を評価するスクリプト。`RunExamples.wls` と同じ作りで、guide ごとに別の context を使う。書く前に、71 個のブロックの括弧・文字列・コメントの対応と、大文字で始まる名前が公開の記号か System の記号か 1〜2 文字の変数であることを、静的に確かめた)と、`CITATION.cff`(著者、所属、ORCID、レポジトリ、ライセンス。版と日付は入れていない)。`wolframscript -file Scripts/RunTests.wls` で 473/473 が通過(2026-12-23、Wolfram Language 15.0.1、利用者の環境。層の名前を渡して 2 つのカーネルに分けて実行)。`Scripts/RunGuides.wls` の最初の実行では、71 ブロックのうち 69 が ok。
- v0.93.6 は例の充実(Kernel とテストの変更はない。合計 473、層は 19):ノートブックを 2 本足した(`Examples/NonAbelian.nb`:入力セル 14。SO(3) の場の中心の flux と Z_2 monopole、O(2) の 2 つの場の Whitney 和の公式、band model の第 2 Stiefel-Whitney 数、SU(2) の鞍点の 2 項と charge、instanton。`Examples/ChernSimonsMaxwell.nb`:入力セル 15。基底状態の縮退度、絡んだ 2 つの Wilson loop の位相、1 つの loop の位相と spin、ずらした写しの重み、cup 積による違い、場所によって変わる積、edge mode)。どのセルも、テストにある構成と式を使い(`NonAbelian-center-monopoles`、`NonAbelian-whitney-sum`、`NonAbelian-band-model`、`NonAbelian-su2-saddle-abelian`、`NonAbelian-su2-saddle-extrapolation`、`NonAbelian-su2-saddle-charge`、`NonAbelian-su2-instanton-phases`、`NonAbelian-su2-instanton-charge`、`Villain-chern-simons-maxwell` で始まる 6 個と `Villain-displaced-linking-number`)、本文の値はテストの期待値(edge mode の図には値を書いていない)。guide では、v0.93.5 の `RunGuides.wls` の最初の実行で分かったことを直した:メッセージの出た 2 個(`nonabelian.md` の `links1`、`links2`、`villain.md` の Cech-de Rham の例)は、場を定義していない例で、同じ形の 3 個(`nonabelian.md` の `links`、`villain.md` の続く 2 個)と合わせて 5 個の fence から `wolfram` を外した(評価されるのは 66 個:bridge 9、categories 2、chern-simons 9、lattice 8、nonabelian 9、operads 7、villain 22)。ok と数えられていたが、定義していない名前か前の例の変数を使っていた 4 か所は、使うものを定義する形にした(`villain.md`:spin structure の等式は flux tube と 8 個の spin structure で確かめる形に、`LinkPathAngle` の例は記号 `fa` に、`ChernSimonsLargeGaugeAnomaly` の例は `dims = {3, 3, 3}` を前に置いた。`bridge.md`:flux の行列 `z` を定義した。後の 2 つの値はテスト `Villain-framed-Wilson-loop-spin`、`Bridge-flux-braiding-unit` の期待値)。見つけ方:guide ごとに、どのブロックよりも前に代入も束縛もされていない名前を静的に並べ、71 個のブロックを読んだ。記号のまま使う名前(`fa`、`A`、`k` など)は、そのままにした。`wolframscript -file Scripts/RunTests.wls` で 473/473 が通過(2026-12-23、Wolfram Language 15.0.1、利用者の環境。層の名前を渡して 2 つのカーネルに分けて実行)。`Scripts/RunGuides.wls` は 66 ブロックが ok。`Scripts/RunExamples.wls` で新しい 2 本はメッセージなし、出力は本文の値のとおり。
- v0.93.7 で加えたもの(Kernel とテストの変更はない。合計 473、層は 19):`Scripts/RunGuides.wls` と `Scripts/RunExamples.wls` が、本文に書いた値と結果を比べる(8 節の値の規則。v0.93.6 では Code が手で照合した)。Wolfram Language のない所で書いたので、同じ規則を Python で書いて、どのコメント・どの Text のセルが値として読まれるかを先に並べた:guide は 151 個(bridge 35、categories 11、chern-simons 10、lattice 6、nonabelian 16、operads 28、villain 45)、ノートブックは 27 個(`ChernSimonsMaxwell.nb` 13、`NonAbelian.nb` 11、`01-LatticeAction.nb` 2、`02-BackgroundAnomaly.nb` 1)。一覧を読んで、別の式のコメントが値として読まれている所がないことを確かめた。式の切れ目は、Python では行と括弧で近似し、スクリプトでは stream の位置を使うので、数は少し違うかもしれない。`Templates/` の 5 つのノートブックで、README を指していた 6 つの文を、説明の移った `docs/guide/` のファイルを指すようにした(利用者の決定、2026-12-23。`.wl` の写しにも同じ置き換えをした。`ExtractTemplates.wls check` で確かめる)。`Examples/NonAbelian.nb` の 1 文を、値から始まる形にした(「1.01358: with 4 intervals; …」)。`wolframscript -file Scripts/RunTests.wls` で 473/473 が通過(2026-12-23、Wolfram Language 15.0.1、利用者の環境。層の名前を渡して 2 つのカーネルに分けて実行)。`Scripts/RunGuides.wls` は 66 ブロック、値 151 個のうち 151 個が一致。`Scripts/RunExamples.wls` は値 27 個のうち 27 個が一致。
- v0.93.8 は例の充実の 3 回め(Kernel とテストの変更はない。合計 473、層は 19):`Examples/Villain.nb`(入力セル 22。Deligne-Beilinson 積の等式、θ 項と位相電荷、奇数の level の zero mode と spin structure の符号、Chen と Tata・Chen の符号、link の和、Z_n の双対性、厳密な期待値と分配関数の双対性、monopole、θ 項の因子)。セルは `docs/guide/villain.md` のコード例(v0.93.7 の `RunGuides.wls` が値まで確かめたもの)の変数名を替えたもので、Chen と Tata・Chen の符号のセルだけはテスト `Villain-chen-tata-grassmann`、`Villain-chen-fermion-sign` の構成と期待値による。本文は値から始まり、22 個の入力セルのうち 19 個が `RunExamples.wls` で比べられる(残りは、読み込みのセルと、記号を含む結果の 2 個)。このノートブックは `Operadica-Tour.nb` の後に評価される。記号のまま使う名前(`fa`、`fb`、`fn`、`fn2`、`fm`、`fp`、`k`、`theta`、`x1`、`x2`、`w0`、`w1`)に、それまでのノートブックが代入していないことを確かめた。例に出てくる Villain の層の関数は 26 個から 55 個になる(93 個のうち)。値の比較の許容差を直した(8 節)。v0.93.7 について、Code は読み取った値を 1 つずつ変えて、比較が違いを見つけることを確かめた:変えられる 177 個のうち 163 個が `values` の失敗になり、残りの 14 個は許容差の中だった(11 個は書いた桁から決まる幅、3 個は下限の 10^-9)。`wolframscript -file Scripts/RunTests.wls` で 473/473 が通過(2026-12-23、Wolfram Language 15.0.1、利用者の環境。層の名前を渡して 2 つのカーネルに分けて実行)。`Scripts/RunGuides.wls` は値 151 個のうち 151 個が一致。`Scripts/RunExamples.wls` は値 46 個のうち 46 個が一致(`Villain.nb` は 19 個)。
- v0.93.9 は例の充実の 4 回め(Kernel とテストの変更はない。合計 473、層は 19):`Examples/Operads.nb`(入力セル 27。木と operad の公理、書き換え規則としての関係式、little cubes と A-infinity operad、生成元と関係式による operad(Lie、Poisson、Gerstenhaber)、loop 空間への little cubes の作用と braid、Barratt-Eccles operad、bar 構成と Eilenberg-MacLane 空間のホモロジー)。それまで、Operads、Loops、BarConstruction の層の関数は、どのノートブックにも出てこなかった。セルは `docs/guide/operads.md` のコード例(`RunGuides.wls` が値まで確かめているもの)の変数名を替えたもの。ガイドの実行が値を比べていない 8 個の値は、テストの式と期待値による(`Operads-words-axioms`、`Operads-words-equivariant`、`Rewriting-As-confluent`、`LittleCubes-axioms-symbolic`、`LittleCubes-equivariance-symbolic`、`AInfinity-dg-operad`、`BarConstruction-homology-K2`、`BarConstruction-EM-simplices`)。27 個の入力セルのうち 18 個が `RunExamples.wls` で比べられる(残りは、読み込みのセルと、記号を含む結果の 8 個)。代入する名前(`assocOperad`、`lieOp`、`poisOp`、`gerOp`、`halves`、`loopProduct`、`cupOne`、`barD`)と、記号のまま使う名前(`mul`、`loopG1`、`loopG2`、`pointX`、`pointY`)は、ほかのノートブックに出てこない。例に出てくる関数は、Operads の層が 0 個から 3 個(12 個のうち)、Loops が 0 個から 5 個(14 個のうち)、BarConstruction が 0 個から 6 個(22 個のうち)、全体では 164 個から 192 個(387 個のうち)になる。v0.93.8 について、Code は `Villain.nb` の値を 1 つずつ変えて確かめた:19 個のうち 17 個が `values` の失敗になり、残りの 2 個は許容差の中だった。v0.93.7 で下限の 10^-9 に隠れていた 3 個は、最後の桁の違いが見つかるようになった。`wolframscript -file Scripts/RunTests.wls` で 473/473 が通過(2026-12-23、Wolfram Language 15.0.1、利用者の環境。層の名前を渡して 2 つのカーネルに分けて実行)。`Scripts/RunGuides.wls` は値 151 個のうち 151 個が一致。`Scripts/RunExamples.wls` は値 64 個のうち 64 個が一致(`Operads.nb` は 18 個)。
- v0.93.10 で加えたもの(Kernel とテストの変更はない。合計 473、層は 19):英語の設計の概観 `docs/DESIGN.md`(利用者の決定、2026-12-23:訳ではなく、短い概観にする。5 節:目的、層と依存関係、方針、確かめ方、分かっている限界)。中身は、この文書の 1 節、2 節、4.1〜4.3 節、7 節の表、8 節と、README、guide の文から取った。新しい主張は足していない。層の依存の表は `Kernel/*.wl` の `BeginPackage` と照らした。README の導入と Layout に、概観を指す行を足した。`wolframscript -file Scripts/RunTests.wls` で 473/473 が通過(2026-12-23、Wolfram Language 15.0.1、利用者の環境。層の名前を渡して 2 つのカーネルに分けて実行)。
- v0.93.11 は例の充実の 5 回め(Kernel とテストの変更はない。合計 473、層は 19):`Examples/Bridge.nb`(入力セル 22。E-infinity operad の cochain への作用と Hirsch の公式、層をつなぐ主張、bar 構成の cocycle としての E_n 構造、近似定理と braid 群のホモロジー、little squares の道からの braiding、K(Z_N, n) の cocycle としての格子の作用)。セルは `docs/guide/bridge.md` のコード例(`RunGuides.wls` が値まで確かめているもの)の変数名を替えたもの。ガイドの実行が値を比べていない 9 個の値は、テストの式と期待値による(`EInfinity-higher-cup`、`Bridge-cup-algebra-over-As`、`Bridge-E-infinity-arity-two`、`Bridge-MacLane-coherence`、`Bridge-flux-braiding-unit`(2 個)、`BarConstruction-loop-suspension`、`BarConstruction-Kudo-Araki`、`Bridge-flat-field-cochain`)。22 個の入力セルのうち 20 個が `RunExamples.wls` で比べられる(残りは、読み込みのセルと、記号を含む結果の 1 個)。このノートブックは、ファイル名の順で `Examples/` の最初に評価されるので、代入する名前(`cochU`、`cochV`、`cochW`、`planeFlux`、`squareRow`、`flatZ4`)は後のすべてのノートブックに残る。どれも、ほかのノートブックに出てこない。記号のまま使う名前は `fu`、`fv`、`fw`、`x1`、`x2`(`x1`、`x2` は `Operadica-Tour.nb` と `Villain.nb` も記号のまま使い、どのノートブックも代入しない)。例に出てくる関数は、Bridge の層が 6 個から 28 個(33 個のうち)、EInfinity が 3 個から 4 個(7 個のうち)、全体では 192 個から 223 個(387 個のうち)になる。`wolframscript -file Scripts/RunTests.wls` で 473/473 が通過(2026-12-23、Wolfram Language 15.0.1、利用者の環境。層の名前を渡して 2 つのカーネルに分けて実行)。`Scripts/RunGuides.wls` は値 151 個のうち 151 個が一致。`Scripts/RunExamples.wls` は値 84 個のうち 84 個が一致(`Bridge.nb` は 20 個)。
- v1.0.0(Kernel とテストの変更はない。合計 473、層は 19):公開している関数の名前と規約を、第 1 位が同じ版の間では変えない、と決めた最初の版(利用者の決定、2026-12-23。8 節)。v0.93.11 で、チュートリアル論文のセル 113 個の出力がすべて一致し(メッセージ 0)、格子の図のデータ 16 組も計算し直せたことを受けたもの。変えたのは、版、README の「Versions」の段落、CHANGELOG、`CITATION.cff`(版と日付)、`docs/DESIGN.md` の冒頭の行と 1 文、`docs/guide/chern-simons.md` の 1 文(framing の重みの導出について)、4.3 節の 1 項目(著者による確認)。`wolframscript -file Scripts/RunTests.wls` で 473/473 が通過(2026-12-23、Wolfram Language 15.0.1、利用者の環境。層の名前を渡して 2 つのカーネルに分けて実行)。`Scripts/RunGuides.wls` は値 151 個のうち 151 個が一致。`Scripts/RunExamples.wls` は値 84 個のうち 84 個が一致。
- v1.0.1(Kernel とテストの変更はない。合計 473、層は 19):チュートリアルが Zenodo で公開された(2026-12-23。doi:10.5281/zenodo.25563844。表題は「Operadica: operads, E_n-monoidal categories and lattice cochains in the Wolfram Language」)。`CITATION.cff` に、`preferred-citation` としてチュートリアルを書いた(型は generic、発行者は Zenodo)。README の冒頭に、チュートリアルへのリンクの 1 段落を足した。ほかに、版と CHANGELOG。`wolframscript -file Scripts/RunTests.wls` で 473/473 が通過(2026-12-23、Wolfram Language 15.0.1、利用者の環境。層の名前を渡して 2 つのカーネルに分けて実行)。`Scripts/RunGuides.wls` は値 151 個のうち 151 個が一致。`Scripts/RunExamples.wls` は値 84 個のうち 84 個が一致。
- v1.0.2(Kernel とテストの変更はない。合計 473、層は 19):段階 3.2。Lüscher の構成(Abe 他、arXiv:2303.10977 が書き下した形)と (49) の比較を、Python の参照実装 `reference/su2luescher_reference.py` で行った(3.9 節の最後の小節、4.6 節の表の 3 行)。Wolfram Language の関数とテストは足していない(利用者の決定、2026-12-23)。ほかに、guide の小節、英語の概観の 2 か所、`reference/README.md`、版と CHANGELOG。`python3 reference/su2luescher_reference.py` は ALL CHECKS PASSED(30 秒)。`wolframscript -file Scripts/RunTests.wls` で 473/473 が通過(2026-12-24、Wolfram Language 15.0.1、利用者の環境。層の名前を渡して 2 つのカーネルに分けて実行)。`Scripts/RunGuides.wls` は値 151 個のうち 151 個が一致。`Scripts/RunExamples.wls` は値 84 個のうち 84 個が一致。
- v1.0.3(Kernel とテストの変更はない。合計 473、層は 19):|ν_c| が 0 になる速さと、重みと補助の変数の和を、Python の参照実装 `reference/su2nuc_reference.py`、`reference/su2weights_reference.py` で調べた(3.9 節の最後の 2 つの小節、4.6 節の表の 4 行)。因子と重みの形はここでの選択で、同論文のものではない。Wolfram Language の関数とテストは足していない(利用者の方針、2026-12-27:この段階は v1.0.x の更新とする。v1.1 に上げるのは、デバッグが済んで実用の段階になってから)。ほかに、guide の小節と節、英語の概観の 2 か所、`reference/README.md`、`reference/su2secondway_reference.py` の説明の 1 文、版と CHANGELOG。`python3 reference/su2nuc_reference.py` と `python3 reference/su2weights_reference.py` は ALL CHECKS PASSED(26 秒と 65 秒)。`wolframscript -file Scripts/RunTests.wls` で 473/473 が通過(2026-12-27、Wolfram Language 15.0.1、利用者の環境。層の名前を渡して 2 つのカーネルに分けて実行)。`Scripts/RunGuides.wls` は値 151 個のうち 151 個が一致。`Scripts/RunExamples.wls` は値 84 個のうち 84 個が一致。
- v1.0.4(Kernel とテストの変更はない。合計 473、層は 19):|ν_c| の候補の因子の積と、't Hooft 線のある格子での (49) の位相(可換な link の場合の cup 積の式)を、Python の参照実装 `reference/su2nucproduct_reference.py`、`reference/su2thooft_reference.py` で調べた(3.9 節の最後の 2 つの小節、4.6 節の表の 3 行)。因子の積と、背景場 B の設定はここでの選択で、同論文のものではない。Wolfram Language の関数とテストは足していない。ほかに、guide の 2 つの小節、英語の概観の 2 か所、`reference/README.md`、版と CHANGELOG。`python3 reference/su2nucproduct_reference.py` と `python3 reference/su2thooft_reference.py` は ALL CHECKS PASSED(31 秒と 39 秒)。`wolframscript -file Scripts/RunTests.wls` で 473/473 が通過(2026-12-29、Wolfram Language 15.0.1、利用者の環境。層の名前を渡して 2 つのカーネルに分けて実行)。`Scripts/RunGuides.wls` は値 151 個のうち 151 個が一致。`Scripts/RunExamples.wls` は値 84 個のうち 84 個が一致。
- v1.0.5(Kernel とテストの変更はない。合計 473、層は 19):ほかの形の 't Hooft 線の輪(可換な link で、線自身の場が (49) の位相に残すもの)を、Python の参照実装 `reference/su2thooftloops_reference.py` で調べた(3.9 節の「ほかの形の 't Hooft 線」の小節、4.6 節の表の 2 行)。設定はここでの選択で、同論文のものではない。Wolfram Language の関数とテストは足していない。ほかに、guide の小節、英語の概観の 2 か所、`reference/README.md`、版と CHANGELOG。`python3 reference/su2thooftloops_reference.py` は ALL CHECKS PASSED(33 秒)。`wolframscript -file Scripts/RunTests.wls` で 473/473 が通過(2026-12-30、Wolfram Language 15.0.1、利用者の環境。層の名前を渡して 2 つのカーネルに分けて実行)。`Scripts/RunGuides.wls` は値 151 個のうち 151 個が一致。`Scripts/RunExamples.wls` は値 84 個のうち 84 個が一致。
- v1.0.6(Kernel とテストの変更はない。合計 473、層は 19):可換でない link での 't Hooft 線の輪((49) の取り方についての平均と、線の超立方体の上の共変な項)を、Python の参照実装 `reference/su2thooftversions_reference.py` で調べた(3.9 節の「可換でない link での 't Hooft 線」の小節、4.6 節の表の 3 行)。平均と項の形はここでの選択で、同論文のものではない。Wolfram Language の関数とテストは足していない。ほかに、guide の小節(前の小節の余分な 1 語の直しと、2 つの文への句)、英語の概観の 2 か所、`reference/README.md`、版と CHANGELOG。`python3 reference/su2thooftversions_reference.py` は ALL CHECKS PASSED(42 秒)。`wolframscript -file Scripts/RunTests.wls` で 473/473 が通過(2026-12-31、Wolfram Language 15.0.1、利用者の環境。層の名前を渡して 2 つのカーネルに分けて実行)。`Scripts/RunGuides.wls` は値 151 個のうち 151 個が一致。`Scripts/RunExamples.wls` は値 84 個のうち 84 個が一致。
- v1.0.7(Kernel とテストの変更はない。合計 473、層は 19):v1.0.6 の「可換でない link での 't Hooft 線」の小節の 2 か所を直した(3.9 節のその小節の結果 7、8、4.6 節の表の 2 行)。holonomy を回す試験の 8 区間の値には 2×10⁻⁴ の積分の誤差があり、「1 次より先は、どちらの閉じた式でもない」は誤りだった(区間を増やすと、回した link の対角成分の位相の和に近づく)。24 通りの軸の順序だけの平均では足りないことが、16 区間で分かった(v1.0.6 は未決と書いた)。参照実装 `reference/su2thooftversions_reference.py` は、普段の実行で回す試験を 4・8・16 区間で計算し、引数 `long` に 3 項目(l、m、n)を足した。Wolfram Language の関数とテストは足していない。ほかに、guide の同じ小節の後半、英語の概観の版、`reference/README.md` の 1 行、版と CHANGELOG。`python3 reference/su2thooftversions_reference.py` は ALL CHECKS PASSED(64 秒)。`wolframscript -file Scripts/RunTests.wls` で 473/473 が通過(2026-12-31、Wolfram Language 15.0.1、利用者の環境。層の名前を渡して 2 つのカーネルに分けて実行)。`Scripts/RunGuides.wls` は値 151 個のうち 151 個が一致。`Scripts/RunExamples.wls` は値 84 個のうち 84 個が一致。
- v1.0.8(Kernel とテストの変更はない。合計 473、層は 19):v1.0.7 の 1 つの文を直した(「8 区間で取り方どうしが 4×10⁻⁵ で合う」。合っていたのは、S と標準の順序の和、4 つの平均どうしで、96 通りの和は 1.5×10⁻⁴ でばらつく。3.9 節の「可換でない link での 't Hooft 線」の小節の結果 7、guide、参照実装の説明文。CHANGELOG の 1.0.7 の段落の同じ言い方は、1.0.8 の段落で断った)。同じ小節に結果 9(2 つの閉じた式 D、KA との比較)を足し、参照実装 `reference/su2thooftversions_reference.py` の普段の実行に、その確かめを足した(式だけの計算。引数 `long` の部分は変えていない)。4.6 節の表に 1 行。Wolfram Language の関数とテストは足していない。ほかに、guide の同じ小節、英語の概観の版、`reference/README.md` の 1 行、版と CHANGELOG。`python3 reference/su2thooftversions_reference.py` は ALL CHECKS PASSED(64 秒)。`wolframscript -file Scripts/RunTests.wls` で 473/473 が通過(2027-01-01、Wolfram Language 15.0.1、利用者の環境。層の名前を渡して 2 つのカーネルに分けて実行)。`Scripts/RunGuides.wls` は値 151 個のうち 151 個が一致。`Scripts/RunExamples.wls` は値 84 個のうち 84 個が一致。
- v1.0.9(Kernel とテストの変更はない。合計 473、層は 19):3.9 節の「可換でない link での 't Hooft 線」の小節に結果 10(雑音を小さくしたときの D − S1、KA − S1 と、S の 2 次の係数)を足し、結果 9 の「KA は S と 2 次で違う」の書き方を直した(v1.0.8 は、1 つの種の 2 つの雑音だけから書いていた)。参照実装 `reference/su2thooftversions_reference.py` の普段の実行に 1 行(雑音を 4 回半分にしたときの比)、引数 `long` に部分 o(雑音 0.025 と 0.0125 での S。8・16 区間)を足した。部分 o の値は、同じ関数を呼ぶスクリプトで計算したもので、`long` の全体は走らせ直していない。この節の Python の一覧の、同じ参照実装の項目の実行時間と `long` の説明を直した(v1.0.6 のままだった)。参照実装の説明文の 1 文(「4 to 5」)も直した。4.6 節の表の 1 行を書き直した。Wolfram Language の関数とテストは足していない。ほかに、guide の同じ小節、英語の概観の版、`reference/README.md` の 1 行、版と CHANGELOG。`python3 reference/su2thooftversions_reference.py` は ALL CHECKS PASSED(66 秒)。`wolframscript -file Scripts/RunTests.wls` で 473/473 が通過(2027-01-01、Wolfram Language 15.0.1、利用者の環境。層の名前を渡して 2 つのカーネルに分けて実行)。`Scripts/RunGuides.wls` は値 151 個のうち 151 個が一致。`Scripts/RunExamples.wls` は値 84 個のうち 84 個が一致。
- v1.0.10(Kernel とテストの変更はない。合計 473、層は 19):3.9 節に小節「電荷の飛ぶ大きさでの instanton の Wilson 作用」を足した(新しい参照実装 `reference/su2action_reference.py`。参照実装は 92 本になった)。v0.85.0 の場の族で、Q_s が飛ぶ大きさでの Wilson 作用を計算し、1 ループの数え方の 6/11 と比べた。「可換でない link での 't Hooft 線」の小節の結果 10 の 2 か所を直した(v1.0.9 の「雑音 0.1 では、KA − S1 は、まだ 2 次の項だけでは決まっていない」は、4 つの配位のうち 2 つにしか当てはまらない。「KA は 2 次の半分ほど」は、1 つの輪と種での値)。そのために、参照実装 `reference/su2thooftversions_reference.py` の普段の実行に 1 行(s² で割った KA − S1 の、雑音 0.1 と 0.00625 での値)を足した。4.6 節の表に 1 行を足し、1 行を読みやすく書き直した。Wolfram Language の関数とテストは足していない。ほかに、guide の 3 つの小節(新しい 1 つと、文を直した 2 つ)、英語の概観、`reference/README.md` の 1 行、版と CHANGELOG。`python3 reference/su2action_reference.py` は ALL CHECKS PASSED(47 秒)。引数 `long` をつけた実行も ALL CHECKS PASSED(168 秒。assert のない 6 行も、用意した出力と一字一句同じ)。`python3 reference/su2thooftversions_reference.py` は ALL CHECKS PASSED(66 秒)。`wolframscript -file Scripts/RunTests.wls` で 473/473 が通過(2027-01-01、Wolfram Language 15.0.1、利用者の環境。層の名前を渡して 2 つのカーネルに分けて実行)。`Scripts/RunGuides.wls` は値 151 個のうち 151 個が一致。`Scripts/RunExamples.wls` は値 84 個のうち 84 個が一致。
- v1.0.11(Kernel とテストの変更はない。合計 473、層は 19):3.9 節に小節「作用が 6/11 より下の場での、重みと電荷」を足した(新しい参照実装 `reference/su2window_reference.py`。参照実装は 93 本になった)。v1.0.10 で見つけた、Q_s = 1 で Wilson 作用が 6/11 より下の場について、面の 2 通りの内挿と整数を v1.0.3 の重みで足したときの P(Q = 1) と、電荷 1 の W₄ の指数を計算した。「電荷の飛ぶ大きさでの instanton の Wilson 作用」の小節に、ρ が 1.2 より大きい所についての断りを足した(Code が v1.0.10 で見つけた点。そのために、参照実装 `reference/su2action_reference.py` に確かめ f と、`long` の 1 行を足した)。guide の「three of thirteen failed」に、一部だけ当たった 1 つを足した(同じく Code が見つけた点)。4.6 節の表に 1 行を足した。Wolfram Language の関数とテストは足していない。ほかに、guide の 2 つの小節(新しい 1 つと、文を直した 1 つ)、英語の概観の版と数、`reference/README.md` の 1 行、版と CHANGELOG。`python3 reference/su2window_reference.py` は ALL CHECKS PASSED(83 秒)。引数 `long` をつけた実行も ALL CHECKS PASSED(493 秒。assert のない 12 行も、用意した出力と一字一句同じ)。`python3 reference/su2action_reference.py` は ALL CHECKS PASSED(50 秒)。引数 `long` をつけた実行も ALL CHECKS PASSED(189 秒。assert のない 7 行も、用意した出力と一字一句同じ)。`wolframscript -file Scripts/RunTests.wls` で 473/473 が通過(2027-01-01、Wolfram Language 15.0.1、利用者の環境。層の名前を渡して 2 つのカーネルに分けて実行)。`Scripts/RunGuides.wls` は値 151 個のうち 151 個が一致。`Scripts/RunExamples.wls` は値 84 個のうち 84 個が一致。
- v1.0.12(Kernel とテストの変更はない。合計 473、層は 19):3.9 節の小節「作用が 6/11 より下の場での、重みと電荷」の読み方を書き直した(v1.0.11 の「6/11 との比較は変わらない」は成り立たない:ここで選んだ、決まった数の重みでは、面の第 2 の内挿と整数を足すと、作用のもっと小さい場(何もない場まで)も電荷 1 を持ちうる)。同じ小節に、3 つの断りを足した(c = 1 の値は窓の場に特有でない。4⁴ の上で作用が 6/11 より下なのは ρ = 0.590 まで。向きの格子の誤差)。4 点とも、Code が v1.0.11 の確認のときに見つけた。参照実装 `reference/su2window_reference.py` に、普段の実行の 3 行(整数 1 つの重み、c = 1 の値の内訳、格子ごとの窓の端と 4⁴ での作用)と、`long` の 3 行(ρ = 0.554、0.562 と、416 個の向き)を足した。guide の同じ小節、4.6 節の表の行、7 節の 1 文も直した。Wolfram Language の関数とテストは足していない。ほかに、英語の概観の版、版と CHANGELOG。`python3 reference/su2window_reference.py` は ALL CHECKS PASSED(94 秒)。引数 `long` をつけた実行も ALL CHECKS PASSED(884 秒。assert のない 15 行も、用意した出力と一字一句同じ)。`wolframscript -file Scripts/RunTests.wls` で 473/473 が通過(2027-01-01、Wolfram Language 15.0.1、利用者の環境。層の名前を渡して 2 つのカーネルに分けて実行)。`Scripts/RunGuides.wls` は値 151 個のうち 151 個が一致。`Scripts/RunExamples.wls` は値 84 個のうち 84 個が一致。
- v1.0.13(Kernel とテストの変更はない。合計 473、層は 19):3.9 節の小節「作用が 6/11 より下の場での、重みと電荷」の結果 1 を直した(v1.0.11 と v1.0.12 は、表の λ = 5 の列を下の端として、P(Q = 1) が選択(c、λ)で約 10⁻⁷ から約 0.5 まで変わる、と書いた。表のどの列も、立方体の角度を鞍点に置き、整数を 4 つだけ足した値で、ほかの変数を全部足した確率ではない。角度を積分して 256 個の整数のどれかを 1 つ増やす重みは、λ = 5 では、λ = 5 の列の 1 万倍より大きい)。表の列の定義を書いた。「ほとんどが第 2 の内挿のもの」と「飛ぶ大きさの下で 0」を、数にした。3 点とも、Code が v1.0.12 の確認のときに見つけた。参照実装 `reference/su2window_reference.py` に、普段の実行の 2 行(κ = 20、λ = 5 での整数 1 つの重み。ρ = 0.59 で、すべての立方体を Gauss 近似にして、整数を 1 つ変える重み)と、`long` の 2 行(c = 1 での第 2 の内挿の分、ρ = 0.554 での第 1 の内挿だけの値)を足した。guide の同じ小節、4.6 節の表の行、7 節の 1 文も直した。Wolfram Language の関数とテストは足していない。ほかに、英語の概観の版、版と CHANGELOG。`python3 reference/su2window_reference.py` は ALL CHECKS PASSED(100 秒)。引数 `long` をつけた実行も ALL CHECKS PASSED(878 秒。assert のない 17 行も、用意した出力と一字一句同じ)。`wolframscript -file Scripts/RunTests.wls` で 473/473 が通過(2027-01-01、Wolfram Language 15.0.1、利用者の環境。層の名前を渡して 2 つのカーネルに分けて実行)。`Scripts/RunGuides.wls` は値 151 個のうち 151 個が一致。`Scripts/RunExamples.wls` は値 84 個のうち 84 個が一致。
- v1.0.14(Kernel とテストの変更はない。合計 473、層は 19):3.9 節の小節「作用が 6/11 より下の場での、重みと電荷」に、結果 3(ρ = 0.59 で全部を足した P(Q = 1))を足した(Code が、v1.0.13 の確認のときにレポジトリの外で計算した。W₃ を v1.0.3 の小節のまま使えば、c = 1〜0.001 で、λ = 5 で 3.18×10⁻³〜3.27×10⁻³、λ = 20 で 1.52×10⁻⁵。何もない場の値の 1.05 倍)。v1.0.13 の、ほかの整数を足すぶんの重みを c = 1 の列と比べた 2 文を取り下げ、c の列が「W₃ の鞍点での値を内挿の重みに入れない選択」であることを書いた。「重みと、鞍点の外の変数」の小節の「λ = 5 で 0.00005 未満」に断りを足した。2 点とも、Code が v1.0.13 の確認のときに見つけた。参照実装 `reference/su2window_reference.py` に、普段の実行の 2 行(確かめ f:全部を足した値と、その内訳)と、`long` の 3 行(表の 8 つの ρ での値、W₃ を鞍点での値で割った値、416 個の向きでの値)を足した。guide の 2 つの小節、4.6 節の表の行、7 節の 1 文も直した。Wolfram Language の関数とテストは足していない。ほかに、英語の概観の版、版と CHANGELOG。`python3 reference/su2window_reference.py` は ALL CHECKS PASSED(101 秒)。引数 `long` をつけた実行も ALL CHECKS PASSED(921 秒。assert のない 20 行も、用意した出力と一字一句同じ)。`wolframscript -file Scripts/RunTests.wls` で 473/473 が通過(2027-01-01、Wolfram Language 15.0.1、利用者の環境。層の名前を渡して 2 つのカーネルに分けて実行)。`Scripts/RunGuides.wls` は値 151 個のうち 151 個が一致。`Scripts/RunExamples.wls` は値 84 個のうち 84 個が一致。
- v1.0.15(Kernel とテストの変更はない。合計 473、層は 19):v1.0.14 の文書の 4 点の直し(Code が、v1.0.14 の確認のときに見つけた)。(1) 3.9 節の小節「作用が 6/11 より下の場での、重みと電荷」の「何もない場の値の 1.05 倍」は、c = 1 での値(λ = 5 でも 20 でも)で、c = 0.001、λ = 5 では 1.08 倍(第 1 の内挿の分が 8.6×10⁻⁵ になる)。比に c を書いた(上の v1.0.14 の行の「1.05 倍」も、c = 1 での値)。(2) 「重みと、鞍点の外の変数」の小節の断りに、λ = 1 を足した(その和は計算していない。何もない場でも、整数 1 つの重みの 256 倍が 3.17 で 1 を超えるので、整数を 1 つまで変える和も使えない)。(3) 結果 3 に P(Q = −1) を足した(c = 1 で、λ = 5 が 3.07×10⁻³、λ = 20 が 1.47×10⁻⁵。P(Q = 1) は 3.18×10⁻³、1.52×10⁻⁵)。(4) CHANGELOG の 1.0.14 の項が、取り下げた 2 文のあった場所に v1.0.13 の参照実装の説明文を挙げなかったことを、1.0.15 の項で断った。参照実装の `whole_way` の説明文を直した(値は変わらない)。参照実装 `reference/su2window_reference.py` に、普段の実行の 2 行(確かめ a の λ = 1 の重み、確かめ f の c ごとの比と P(Q = −1))を足した。`long` で増える行は変えていない。guide の 2 つの小節、4.6 節の表の行、7 節の 1 文も直した。Wolfram Language の関数とテストは足していない。ほかに、英語の概観の版、版と CHANGELOG。`python3 reference/su2window_reference.py` は ALL CHECKS PASSED(102 秒)。引数 `long` をつけた実行も ALL CHECKS PASSED(891 秒。assert のない 20 行も、用意した出力と一字一句同じ)。`wolframscript -file Scripts/RunTests.wls` で 473/473 が通過(2027-01-02、Wolfram Language 15.0.1、利用者の環境。層の名前を渡して 2 つのカーネルに分けて実行)。`Scripts/RunGuides.wls` は値 151 個のうち 151 個が一致。`Scripts/RunExamples.wls` は値 84 個のうち 84 個が一致。

### Python 参照実装(整数・有理数の厳密計算)

- `cubical_reference.py`:δ²=0、Leibniz 則、∪ の結合則、(A3)(d ≤ 4 の全次数)、
  Steenrod の規約、arXiv:2303.06160 付録 A の 1〜3 次元の成分公式、Hirsch 公式の欠損
- `gauge_reference.py`:5 節の恒等式、't Hooft flux で ΣP(B) = 2 Pf(z)、相互 braiding との一致
- `correction_reference.py`:係数の探索(乱数で作った cochain の上の線形方程式として。立方格子と単体)。(A3) が 3 つの ∪₁ の項の一意な結合であること
  (次数 (2, 2) まで)、Chern–Simons のゲージ変分から補正項 `−(k/2) a∪₁δn` と全微分の係数が一意に決まること、補正項の候補がないと解がないこと
- `encategory_reference.py`:標準例が公理を満たすこと、ゲージ不変性、符号を変えた六角形が
  落ちること、Z_N 上の構造の個数、coherence(長さ 6 まで)、
  U(1)_k の線の圏(k ≤ 9 の奇数で、`Z_2k^(2) = Z_k^(4) ⊠ sVec` と、level 4k の fermion の中心化部分であること)
- `operad_reference.py`:対称群の規約と同変性(End、語、little cubes)、
  分離被覆の脈体の Betti 数
- `ainfinity_reference.py`:Koszul 符号つきの公理、d²=0 になる符号則(双線形な 128 通りのうち 4 通り)、
  導分であること、associahedron の面の数・Euler 標数・ホモロジー(n ≤ 7)
- `presented_reference.py`:入れ替えと接ぎ木の整合、自由 operad での同変性、Com・Lie・Ass・Poisson の次元、
  P₂・P₃ の次数ごとの次元(arity 5 まで)、Koszul 符号を落とすと別の operad になること、正規形、
  商での operad の公理(符号つき)、語の operad との一致、射、C_n(k) の Betti 数、Koszul 双対の母関数
- `einfinity_reference.py`:Barratt–Eccles operad の公理(Koszul 符号つき)、F_nE(k) の Betti 数と Pₙ の次元の一致、
  table reduction が鎖写像であること、立方体(n ≤ 3)の上での (L)・(C)・(E)、格子上での三つの法則、
  arity 2 が ∪ᵢ であること(d ≤ 4)、Hirsch 公式(d ≤ 4)
- `bar_reference.py`:反復 bar 構成の d² = 0(レベル 4 まで)、積の結合則・次数付き可換性・導分であること、懸垂、
  K(Z_N, n) のホモロジー(n ≤ 3 で N ≤ 6、n = 4 で N ≤ 4)と Z₂ × Z₂、単体的な K(A, n) のホモトピー群とホモロジー、
  余境界が五角形・六角形・二重 braiding の式であること、cocycle ⇔ Eₙ 構造(102 個の圏)、cycle の上の値が spin と
  相互 braiding であること、構造の個数
- `simplicial_reference.py`:単体の上の δ² = 0、Leibniz 則、結合則、(A3)(次数 3 まで)、Hirsch 公式が厳密に成り立つこと、
  Pontryagin 平方の恒等式、整数核、`(k/N²) A∪δA` が Vec の associator であること(N ≤ 5)、
  `(p/2N) P(B)` が cocycle でその類の位数が spin の分母であること(N ≤ 4)、∪₁ の項が必要であること。実行に 30 秒ほどかかる
- `approximation_reference.py`:Com・Ass・Lie の指標、その自由代数(次数付きの Witt の公式)、Pₙ の指標(arity 4 まで)、
  自由 Pₙ-代数と H_*(ΩⁿΣⁿX; Q) の一致(n ≤ 3、球面 1 個と楔 7 通り、arity 4 まで)
- `loops_reference.py`:little cubes のループ空間への作用の単位・合成・同変性(n ≤ 3、乱数で作った有理数の配置)、
  近似写像が代数の射であること、n ≥ 2 で 2 つの立方体を入れ替える道
- `braiding_reference.py`:配置の道の braid(`SwapPath` の半分が σ、全部が σ²。乱歩 300 本で指数和 = 半回転の数。
  3 個で指数和 = 巻き数の和の 2 倍と、標本の細かさに依らないこと)、列を入れた道が block の braid であること、
  その位相が `−R + c(A, B) + R′` であること(列は (2, 3) まで)、(1, 2) と (2, 1) が六角形 1 と 2 に同値であること(乱数のデータ 400 個)、
  pure braid の位相のゲージ不変性、`SwapHomotopy` が端点を固定したホモトピーであること(33 × 33 の格子点で配置が正しいこと)
- `steenrod_reference.py`:Sq⁰ の値が 2 乗であること、`δ(Sq^k x)` の式(単体で p ≤ 3、立方格子で 4 次元まで)、
  K(Z₂, n)(n ≤ 3)で `Sq¹B ≡ δB/2`(mod 2)、`(1/2) Sq^k B` が cocycle であることと類の位数
  ((n, k) = (1, 1)、(2, 1)、(3, 1) で 1、(2, 2)、(3, 2) で 2)、Z₃ では `(1/2) B∪B` が cocycle でないこと
- `braidgroup_reference.py`:Fuks–Vainshtein の複体の d² = 0(k ≤ 10)、H_*(Br_k; Z)(k ≤ 8)とコホモロジーとの整合(普遍係数定理)、
  Z₂ 係数の Betti 数 = 2 の冪への分割の数、Barratt–Eccles operad の軌道の複体(k = 2 で実射影空間、F₂ で braid 群(k = 3, 4)、
  F₃E(3) と operad 全体で H₁ = Z₂)
- `villain_reference.py`:Deligne–Beilinson 積の曲率とゲージ変換・大きいゲージ変換の恒等式(立方格子と単体、次数 (1,1)、(1,2)、(2,1)、(2,2)。
  2π を 3 通りの整数に置き換えて確認)、modified Villain の Chern–Simons が積の半分と ∪₁ の補正であること、
  平坦な Z_N 場の上で偶数 level の Chern–Simons が level −k/2 の Dijkgraaf–Witten の類になること(N ≤ 5)、奇数 level では cocycle にならないこと、
  積の次数付き可換性(ゲージ変換 λ、m と `F_A∪₁F_B` の項。この項を落とすと成り立たないこと)、
  θ 項の分解と Witten 項のゲージ変分(p = 1 は立方格子と単体、p = 2 は単体)、四次元トーラスの位相電荷が Pfaffian であること、
  differential cochain の d² = 0・Leibniz 則・結合則・可換性のホモトピー(立方格子は 5 次元まで、単体は次数 (3, 3) まで)、
  Villain 場が differential cochain であること、`Σ a∪δa` の零モードの数(三次元トーラス 10 通り)、大きいゲージ変換の合成則
- `oddlevel_reference.py`:奇数 level の恒等式(inflow、アノマリー、降下、cocycle、Gu–Wen の形、level 4k。立方格子と単体)、
  三次元トーラス 4 通りの上で、アノマリーの和が奇数になりうること、flux の読み出し、8 個の符号のそれぞれが条件 (i)・(ii) を満たすこと、
  線形方程式の解の取り方に依らないこと、2 つの符号の比が平坦な 1-cochain で書けること、まっすぐな flux の管の符号、
  類の代表の上の二次の精密化がちょうど 8 個であること、座標平面の中の flux では `m∪n + n∪m + δm∪m = 0` であることと、
  その上で符号が平面の中の類だけで決まること(三次元トーラス 3 通り、8 個の符号、3 つの方向、平面のすべての位置)
- `cech_reference.py`:平坦な Villain 場から作った Čech–de Rham の 3 つ組の条件(立方体の上の原始関数、遷移関数、三重の重なりの整数、
  Čech cocycle 条件。3×3×3 と 3×4×5)、Chern 数が flux に等しいこと、monopole があると原始関数が作れないこと、
  背景場を入れた `Q(n + B/N)` の展開と交差項の恒等式、inflow の恒等式、level kN² との関係(立方格子と単体)、
  平坦な Z_N 場の上で `(K/2N²) Q(B)` が `(p/2N) P(B)` に 1 を法として等しいこと
- `star_reference.py`:星積の積分に使う鎖を錐で作り、3 つの条件を順序のついた鎖の上で確かめること(消える項を落とす前と後。3×3×3 と 3×4×5)、
  閉じた式との一致、ξ による不変性と整数 m による整数の変化(どちらの因子でも)、平坦な Villain 場の 3 つ組の上で 4 つの寄与が
  `Σ(a/τ)∪(F_B/τ)`、0、`−Σ n∪(b/τ)`、0 に等式として等しいこと、大きなゲージ変換での変化が `−Σ q(m, n)` で奇数になりうること、
  2 つの因子の入れ替えでの差が `−Σ(F_A/τ)∪₁(F_B/τ) + Σ n∪₁n′` であること(3×3×3、3×3×4、3×4×5 を 3 通りずつ)、
  同じゲージ変換を両方の因子に施したときの変化が `−⟨m∪N + N∪m + δ̌m∪m, σ₀₃⟩` であること、大きいゲージ変換が 3 つ組のゲージ変換で
  あることと、そのときの対が `Σ q(m, n)` であること(同じ格子)
- `grassmann_reference.py`:Grassmann 積分の符号。6 つの面の並べ方 720 通りのうち (ii) を満たすのが巡回的な 12 通りだけであること
  (3×3×3 と 3×4×4)、`∪₁` が結ぶ面の対、まっすぐな管で −1(7 通りの大きさ)、link の境界で +1、2 本の link で −1、
  (i)・(ii)、8 個の符号が境界条件つきの積分に一致すること(3×3×3、3×3×4、4×4×4)
- `wilson_reference.py`:framing のある Wilson loop。背景の flux への応答、ゲージ変換と大きいゲージ変換での変化(3×3×3 と 3×4×5、level 1〜3)、
  曲線の変形での位相が `−Σ q(v, b)/2k` であること(3×3×3 と 3×3×4、level 1〜4)、自己絡み数 0・1 と絡み 2(3 通りの大きさ)、
  奇数 level で電荷 k の線が Grassmann 積分の符号になること
- `kuhn_reference.py`:鎖の site が双対格子の三角形分割(1 つの双対の立方体に 6 個の四面体)で、閉じた多様体の基本 cycle であること(3×3×3 と 3×4×5)、
  その cocycle の上の符号が解の取り方に依らないこと、z の拡張であること、(i)、Steenrod の ∪₁ についての (ii)、
  降下が ∪₁ の対を保つこと(3×3×3 と 3×3×4、8 個の spin 構造)、三角形分割の上の Gu–Wen の Grassmann 積分(順序、ずれがすべての辺の和であること、
  境界がその和になる鎖、8 個の符号との一致。3×3×3、3×3×4、4×4×4、3×4×5)
- `latticedb_reference.py`:arXiv:2601.15939(第 1 版)の式をそのまま実装したもの。cycle (7.36)〜(7.43) の 3 つの条件(印刷された (7.43) では 3 つ目が符号だけ合わないこと、
  符号を逆にすると成り立つこと。3×3×3 と 3×4×5)、その site の部分の三角形分割、同論文の積と cycle による積分が ξ で不変・m で整数だけ変わり
  `star_reference.py` の積分と整数だけ違うこと(3 通りの順序)、(13.1)、半整数の積分 (7.53) のゲージ不変性、
  その Villain 形式での式と framing のある Wilson loop との一致(3×3×3 と 3×3×4)
- `links_reference.py`:link の角度から作った Villain 場(`δn = −δf`、ゲージ変換が λ と m になること、粗い配位の monopole。3×3×3、3×4×5、3⁴)、
  一様な flux の配位の Chern 数と降下、4 次元の位相電荷が Pfaffian であること(3⁴ と 3×4×3×4)、3 次元の Chern–Simons の位相が
  ゲージ変換と Z_k の 1-form 対称性で不変であること(level 1〜4、2 通りの境界条件。3×3×3 と 3×4×5)
- `array_reference.py`:配列の上の δ、∪、∪ᵢ(配列を 1 つ回すことが x + μ̂ での値)が `cubical_reference.py` の cell ごとの式と一致すること
  (2×3、2×3×4、3×2×2、2×3×2×3 のすべての次数)、項を乱数で決めた局所的な演算(arity 2 と 3)、link の角度から作る Villain 場・admissibility・monopole が
  `links_reference.py` と一致すること(3×3×3、3×4×5、3⁴)、6⁴ の位相電荷が Pfaffian であること、6³ の Chern–Simons の位相がゲージ不変であること
- `observables_reference.py`:長方形の loop の角度(配列)が道に沿った和と一致すること(辺が格子の長さ以上の場合を含む)、閉じた道のゲージ不変性、
  loop の角度と曲率の和の差が整数であること(Stokes)、Polyakov loop とその差、Z_k の 1-form 対称性(3×4、3×4×5、2×3×2×3)、
  一様な flux の loop が `exp(2πi r t z/(L L))` であること(4³、3×4×5、3⁴)
- `duality_reference.py`:Z_N の模型の分配関数(coboundary の部分群を並べたものが、配位の全数え上げと一致すること)、閉じた cochain の数え上げ、
  偶の重みでの双対性(1〜3 次元の 18 通り。Z₂、Z₃、Z₄、Z₆)、閉じた cochain の和がひねった sector の和であること、転送行列と 2 次元のゲージ理論、
  Villain の重みの Fourier 係数と Z_N の上の変換(数値)。実行に 15 秒ほどかかる
- `expectation_reference.py`:完全な部分の長さ G(s) を、スカラーの Green 関数で成分ごとに計算したものと、射影の線形代数で計算したものの一致
  (次数 1〜3。3×4、2×5、3×3×3、2×3×4、2×2×3、2⁴)、`G(δb) = |δb|²`、調和・余完全な cochain で 0、類の代表と調和な代表の差が完全であること、
  辺の長さが等しい格子の plaquette の値、2 次元で期待値の式が指標展開と一致すること(数値)。実行に 30 秒ほどかかる
- `monopole_reference.py`:全域木の数(行列木定理と固有値の積)、`det′(δ†δ) = (Vτ)^binom(d−1, k)`、整数の coboundary・cycle の格子の行列式
  (1〜4 次元の 14 通りの格子)、完全・調和・余完全の分解、modified Villain の分配関数の双対性(12 通りの格子、p = −1 から d − 1)と指標展開との一致、
  元の Villain 模型の 2 つの形(整数の双対模型と、modified Villain × monopole の気体)の一致を数え上げで
  (2 次元の XY 模型、3 次元のゲージ理論、辺の長さ 1 を含む格子、2×2×1×1 のゲージ理論。2×2×2 の XY 模型は 10⁻⁴ まで)。実行に 1 分ほどかかる
- `gas_reference.py`:monopole の flux(Green 関数と射影の一致)、位相のついた θ 関数の比、元の Villain 模型の期待値について、
  すべての monopole の sector の和と整数の双対模型の一致(2 次元の XY 模型、3 次元のゲージ理論の 2×2×2 と 2×2×3、辺の長さ 1 を含む格子)、
  3×1 の格子の閉じた式、最近接の対だけで打ち切ったときの誤差、`VillainMonopoleField` の紐。実行に 1 分半ほどかかる
- `fourier_reference.py`:Fourier 変換による E、Φ、G、sector の重み、期待値、分配関数の対数が、小さい格子の厳密な値と一致すること、
  16³ と 8⁴ の plaquette の `2(V − 1)/(dV)`、16³・8⁴・32×32 の値。実行に 10 秒ほどかかる
- `translations_reference.py`:並進についての和(相関を Fourier 変換で計算する)が、異なる sector をすべて並べた和と一致すること
  (sector を変えない並進、−M が M の並進になる場合、重ねて与えた sector を含む)、`VillainMonopolePairs` での和との一致、16³・8⁴・32×32 の値。実行に 10 秒ほどかかる
- `pairs_reference.py`:すべての対の和(自己相関を Fourier 変換で計算する)が、対をすべて並べた和と一致すること、
  すべての monopole の配位の和と比べたときの 3 つの見積もりの誤差(3×3 と 4×4 の XY 模型、2×2×3、3×3×3)、16³ と 32×32 の値。実行に 20 秒ほどかかる
- `thooft_reference.py`:双対 cochain の性質、Wilson 演算子と 't Hooft 演算子の期待値の式が、Hodge 分解を使わない直接の計算と一致すること、
  演算子を含む双対性(整数の cochain では位相なし、有理数の cochain では位相つき。2 次元から 4 次元の小さい格子)、32×32・16³・8⁴ の値。実行に 30 秒ほどかかる
- `theta_reference.py`:4 次元のトーラスの上で `Σ F∪F` が flux の Pfaffian になること、θ 項を入れた分配関数の比と Wilson 演算子の期待値が定義からの計算と一致すること、
  `Z(τ)(Im τ)^(3V/2)` の SL(2, ℤ) 不変性(5 つの格子、100 例)、対の和の 2 つの形(Witten 効果)。実行に 1 分ほどかかる
- `dyon_reference.py`:`Σ(u∪v + v∪u) = 2⟨u, B v⟩` と B の性質、θ 項のもとでの Wilson 演算子と 't Hooft 演算子の期待値が定義からの計算と一致すること
  (2⁴ と 2×2×2×3)、θ = 0 と n₀ = 0 の極限、θ → θ + 2π の関係、4⁴ の値。実行に 30 秒ほどかかる
- `xuchen_reference.py`:`det′(d_kᵀ d_k) = (Vτ)^binom(d−1, k)` と、その交代積(arXiv:2410.11034 の (5.12) の Reidemeister torsion)が 1 であること(1〜4 次元の 10 通りの格子。厳密)、
  U(1) の level 1〜12 の Gauss–Milgram の和、同論文の (2.6) の Chern–Simons 項の 1-form のゲージ変換での変化((2.8)、(2.9))
- `csmaxwell_reference.py`:3 次元トーラスの Chern–Simons–Maxwell 理論(arXiv:2410.11034 の 5 節)。flux の類、運動量空間と位置空間の行列式の一致、
  level 0 で modified Villain の分配関数になること、`f(q) → k²`、縮退 |k|(k = 2、4、6 と、奇数の 1、3、5)。実行に 20 秒ほどかかる
- `cswilson_reference.py`:Chern–Simons–Maxwell 理論の Wilson loop。運動量空間と位置空間の一致、20³ と 32³ での絡みの位相、Chern–Simons 核の零点。実行に 25 秒ほどかかる
- `csspin_reference.py`:1 本の Wilson loop の位相。ずらした曲線との絡み数(cup 積との一致、8 つの向き)、spin 1/(2k)、framing の重みが β/k で変わること。実行に 50 秒ほどかかる
- `cslayer_reference.py`:τ に依る cup 積での Chern–Simons–Maxwell 理論(Xu–Chen の 7.2 節、Fig. 22)。(q_x, q_y) ごとの、τ の位置を添字とする行列の Gauss 積分。層の規則 F と F′、static な line の磁束の profile、
  層をまたぐ長方形の Wilson loop の位相(差は磁束の保存で決まり、和は規則に依る)、4 回の変更。1 つの規約では `cscup_reference.py` と一致。浮動小数点の計算
- `csquadrant_reference.py`:場所に依る cup 積の続き。場の強さの項 `χ H(dA, dA)` としての書き直し(整数)、`cslayer_reference.py` の項の表との一致、static な line の磁束の象限ごとの値、層をまたぐ位相の差 x − y との一致(4〜5 桁)、
  framing の重みとの一致、規則に依る割合 u が β/k で変わること。実行に 15 秒ほどかかる
- `csframing_reference.py`:framing の重みの式。位相が、ずらした曲線との絡み数の重みつきの和に厳密に等しいこと(同論文の (7.7))、重みの octant ごとの和と `csspin_reference.py` の曲線の値、`csquadrant_reference.py` の象限の磁束との一致、
  質量が小さいときの e の形。実行に 5 秒ほどかかる
- `cstwist_reference.py`:層をまたぐ位相を同論文の (7.7) の言葉で。すべての磁束の管が 4 分の 1 回るときの値 ±1 と、2 つの規則の x + y(β/k = 0.1 から 1/80 まで)。標準ライブラリの消去が τ 方向に長い格子でも正確なこと。実行に 1 分ほどかかる
- `csflow_reference.py`:層をまたぐ磁束の通り道。位相が、line を通る半平面を横切る磁束の 2 倍であること、層の下と上の磁束の並び(符号が交代する 4 本の腕)、腕が終わる面と始まる面、半平面を横切る場所、剛体の管との比較。実行に 1 分ほどかかる
- `csramp_reference.py`:cup 積を T 層かけて変える場合。ゲージ不変性、T = 1 と `cslayer_reference.py` の一致、x − y = e、2 つの規則の x + y が同じ値に近づくこと(β/k = 0.1、0.05)。実行に 40 秒ほどかかる
- `csposition_reference.py`:位置空間の Chern–Simons–Maxwell 理論(場所に依る cup 積。χ が 3 つの座標に依る場合を含む)。ゲージ不変性と `χ H(dA, dA)` の恒等式(整数)、運動量空間の参照実装(`cscup_reference.py`、`cslayer_reference.py`、`csramp_reference.py`)との一致、テストの数値。実行に 5 秒ほどかかる
- `csadiabatic_reference.py`:cup 積をゆっくり変えたときの位相の式。記号(χ が一定の理論の核と、層 1 つの変化)の確認、χ が一定の理論で平らな長方形の位相が 0 であること、端の寄与の関係、式の x、y と `csramp_reference.py` の外挿の値との一致(β/k = 0.1、0.05)、χ の上げ方の形に依らないこと。実行に 45 秒ほどかかる
- `csslow_reference.py`:ゆっくり変えたときの位相の閉じた形。`csadiabatic_reference.py` の数値との一致(運動量 1 つずつと、格子の和)、4 回の変更、磁束の重なりの形、Gauss 積分の場だけからの計算、無限に大きい格子での値と 2 つの極限(m²/(4π)、m/(2√2) − 1)、4 回の変更を通る長方形、テストの数値。実行に 6 秒ほどかかる
- `cschain_reference.py`:層 1 つで cup 積を変える場合の、磁束の鎖としての解。3 項の漸化式(Gauss 積分の場との比較)、step のまわりの磁束、規則 F と F′ の位相(Gauss 積分との比較)、無限に大きい格子での値、x − y = e、小さい m と大きい m の極限(係数 0.136688)、テストの数値。実行に 7 秒ほどかかる
- `csprofile_reference.py`:χ を何層かかけて変える場合の、3 重対角の連立方程式としての解。層 1 つの式との一致、χ の変わる slice の磁束と位相(Gauss 積分との比較)、x − y が profile に依らないこと、T を大きくしたときの 1/T² の近づき方、大きい m での T を固定した残りと T/m の関数(小さい m の側だけ)、磁束が静的な値に追いつく前に和が決まる例、テストの数値。実行に 6 秒ほどかかる
- `cscycle_reference.py`:cup 積の規約の一周(4 回の変更)の、1 本の鎖としての解。4 回の変更の漸化式の項(Gauss 積分の場との比較)、一周を通る長方形の位相(Gauss 積分との比較)、変更の間の層への依り方、大きい m の係数 1/5 と小さい m の m²/π、一周の位相の表(一部)、4 つのホモトピーの項の和が (dA)_xy² になること、テストの数値。実行に 6 秒ほどかかる
- `cssense_reference.py`:一周の向き。逆回りの一周(漸化式の項の符号、鏡映の関係、Gauss 積分との比較)、一周の間に static な line の磁束が 4 つの半平面を横切る量(Gauss 積分の場から数えて、−X/2 と比べる)、line からの距離ごとの内訳、テストの数値。実行に 11 秒ほどかかる
- `csconstant_reference.py`:ゆっくり変える極限の、大きい m での定数。χ の積分の閉じた形(数値積分との比較)、2 つの角度で書いた無限に大きい格子の値、m = 3200 までの展開、運動量 (0, π) のまわりの積分(−1/2)、ramp の間に半平面を横切る磁束の距離ごとの内訳(24×24×96、T = 1、8)、テストの数値。実行に 20 秒ほどかかる
- `cscrossing_reference.py`:半平面を横切る磁束を、鎖の解から距離ごとに。位相との厳密な関係、Gauss 積分の場との比較(24×24×96、4 層)、G の偶の部分のゆっくりの極限、ゆっくりの極限での距離ごとの値と管の磁束との比(96×96 の運動量)、32 層の ramp、テストの数値。実行に 15 秒ほどかかる
- `cupconvention_reference.py`:cup 積のほかの規約(方向ごとの符号の列)、その間のホモトピー、場所に依る cup 積。Leibniz 則、鏡映、∪₁ との関係、
  4 つのホモトピーの和が次数 −2 の演算の境界であること、作用のゲージ不変性、Xu–Chen の Fig. 21b の規則との比較(符号の決定と、差が局所項であること)。整数の厳密な計算
- `cscup_reference.py`:cup 積をほかの対角方向にずらした Chern–Simons–Maxwell 理論。核の恒等式、鏡映との関係、4 つの cup 積での 1 本の loop の位相。実行に 25 秒ほどかかる
- `templates_reference.py`:`Templates/` のノートブックで使う恒等式のうち、テストにないものの確認(立方格子と単体の上)
- `su2interpolation_reference.py`:Zhang–Chen(arXiv:2411.07195)の、SU(2) の場の面と立方体の中への内挿。g₊、g₋、g̃_x の端の値と共役((21)、(26)、(42))、r̂((36)〜(38)。弧の上にあることと、角度が y に比例しないこと)、4 通りの h の (29)〜(31)、(33)、線 R と (52)、
  立方体の境界の上の T が 12 本の辺で一致すること、テストの数値、h の折れ目、乱数の link で u_c が −1 に近づく割合。SU(2) の元は四元数で持つ(Wolfram Language の側は行列)。浮動小数点の計算で、実行は 5 秒ほど
- `su2saddle_reference.py`:Zhang–Chen の (49)(SU(2) の Chern–Simons 位相の鞍点)の数値積分。`su2interpolation_reference.py` を読み込む。可換な場の式、ゲージ不変性、基点への非依存、閉じた格子での和 (53)、
  連続極限での (1/4π)∫tr(F∧F) との比(A、−A、link を転置したもの)、ξ = − の面のある場、テストの数値。浮動小数点の計算で、実行は 20 秒ほど。引数 `long` をつけると、細かい格子と粗い場での和も出す(全部で 5 分ほど。そこには assert がない)
- `su2grid_reference.py`:(49) の数値積分を、場に合わせた格子と外挿で。`su2saddle_reference.py` を読み込む。等間隔のリストでの一致、可換な場(格子が等間隔のまま。外挿と式)、ゲージ不変性、細分での差の比、
  閉じた格子での和 (53)(滑らかな場、1 本の link を −1 倍した場、粗い場)、格子の不均一さ、テストの数値。浮動小数点の計算で、実行は 30 秒ほど。引数 `long` をつけると、32 区間と 64 区間からの和も出す(全部で 7 分ほど。そこには assert がない)
- `su2charge_reference.py`:鞍点での電荷(超立方体ごとの (49) の位相の和の 1/2π 倍)を、電荷の分かっている配位で。`su2saddle_reference.py`、`su2grid_reference.py` を読み込む。instanton の密度の符号(差分)、link の閉じた形、一定の磁束(2nn′)、
  格子に切り取った instanton(±1。小さいと 0)、ゲージ変換と雑音、電荷のない場、テストの数値。浮動小数点の計算で、実行は 30 秒ほど。引数 `long` をつけると、6⁴、ρ を変えた場合、外挿も出す(全部で 1 分半ほど。そこには assert がない)
- `su2instanton_reference.py`:中心を任意の位置に置いた instanton の link と、鞍点での電荷の飛ぶ大きさ。`su2charge_reference.py` を読み込む。link の閉じた形と軸の上の極限、面の中心の閉じた形(ρ = 0.55802)、5 つの位置での Q_s(飛びの前後)、
  飛ぶ場所の二分法(超立方体 0.908、立方体 0.7551、面 0.5580)、立方体の loop の最小、飛びの大きさ(π、π/2)、4⁴ と 6⁴ の位相、テストの数値。浮動小数点の計算で、実行は 30 秒ほど。引数 `long` をつけると、4 本の線分の上の 16 か所、link の小さい ρ、6⁴ の格子点、格子点の近くも出す(全部で 3 分ほど。そこには assert がない)
- `su2secondway_reference.py`:instanton の中心のまわりの面を第 2 の方法(ξ = −)で内挿したときの電荷と、立方体の loop が −1 になる所のまわりの位相。`su2instanton_reference.py` を読み込む。第 2 の方法の道、向き ±t での Q_s(面 (3, 4)、(1, 2)、(2, 3))、2 つの枝の差(2π、π/2)、傾けた向き、ゲージ変換、
  巻き数と距離の 2 乗、テストの数値。浮動小数点の計算で、実行は 30 秒ほど。引数 `long` をつけると、6 つの面、ρ = 0.1〜1.6、向きの角度、細かい円と広い円も出す(全部で 4 分ほど。そこには assert がない)
- `su2singular_reference.py`:立方体の中への内挿が定まらない所((54)〜(57))と、そのまわりの (49) の位相。`su2saddle_reference.py` と `su2grid_reference.py` を読み込む。u_c(y*) = ∓1 になる link の変形(Newton 法)、4 種類 × 4 か所の巻く回数、近くにある別の項目、向きのまわりの回数、テストの数値、
  巻かない所での位相の差。浮動小数点の計算で、実行は 1 分ほど。引数 `long` をつけると、半径 0.03 と 16 区間、向きの角度 0.15 と 16 点、一覧にない所での位相の差も出す(全部で 4 分ほど。そこには assert がない)
- `su2axes_reference.py`:(49) を、軸の入れ替えと反転(384 通り)で書いた場合。`su2saddle_reference.py` と `su2grid_reference.py` を読み込む。リストと書き換えた場の一致、24 通りの順序、反転、可換な link の閉じた形と 384 通りの厳密な 2 次形式、(73)(2 本の link を変える)、
  閉じた格子での和、角度の大きさ、なめらかな場、テストの数値。浮動小数点と、可換な形では分数の計算で、実行は 40 秒ほど。引数 `long` をつけると、384 通りすべて(テスト用の場と、なめらかな場)と instanton も出す(全部で 4 分ほど。そこには assert がない)
- `su2abelian_reference.py`:可換な link での (49) の極限と cup 積、arXiv:2406.06673 の (24)〜(26)。`cubical_reference.py`、`cupconvention_reference.py`、`su2axes_reference.py`、`su2grid_reference.py` を読み込む。(24)〜(26)(16 通りの規約。2⁴ と 3⁴)、(49) と 16 通りの規約、その平均、2 つの coboundary の恒等式、M と N を決めるもの、24 通りのリスト、外れた予想、
  SU(2) の関数との比較(磁束と雑音の場)、テストの数値。恒等式は分数の厳密な計算、SU(2) の関数は浮動小数点で、実行は 15 秒ほど。引数 `long` をつけると、16、32 区間からの外挿も出す(40 秒ほど増える)
- `su2luescher_reference.py`:(49) と Lüscher の構成の比較。構成は arXiv:2303.10977 の (3.5)〜(3.20)、(4.2)(B_p = 0)。`su2saddle_reference.py`、`su2charge_reference.py`、`su2instanton_reference.py` を読み込む。同論文が述べる性質(角の値、cocycle 条件)、ゲージ不変性、可換な場、超立方体ごとの (64) と (49) の一致、標準の線の順序、
  格子全体の和(磁束、instanton)、冪を取る元が −1 を通る大きさと、そこでの体積の飛び。浮動小数点の計算で、実行は 40 秒ほど。引数 `long` をつけると、instanton のほかの大きさ、3⁴ の磁束、荒い場も出す(全部で 3 分ほど。そこには assert はない)
- `su2nuc_reference.py`:|ν_c| が 0 になる速さ。`su2secondway_reference.py`、`su2singular_reference.py`、`su2interpolation_reference.py` を読み込む。(+, +) の立方体の零点(m₋/距離、楕円の上の R と冪、1 次式の係数)、(−, −) の u_c(3/4) = +1、(−, +) の向きの零点、一覧にあって位相が巻かない項目での位相の成分。
  浮動小数点の計算で、実行は 30 秒ほど。引数 `long` をつけると、円、回した楕円、一般の位置の中心、ξ = − の 6 か所と 3 つの向き、巻かない 2 か所と対照も出す(全部で 20〜40 分。そこには assert はない)
- `su2weights_reference.py`:重みと、鞍点の外の変数の和。`su2instanton_reference.py`、`su2interpolation_reference.py`、`su2secondway_reference.py` を読み込む。立方体を共有する 2 つの超立方体の重み、instanton の 3 つの位置(超立方体、立方体、面の中心)での、飛びの前後の P(Q = 1)。共役勾配法、1 次元の積分、球面の格子。
  標準ライブラリだけの浮動小数点の計算で、実行は 1 分ほど。引数 `long` をつけると、3 つの族のすべての大きさ、3 組の (κ, λ)、3 つの冪、104 個の向き、c と λ の違いも出す(全部で 15〜30 分。そこには assert はない)
- `su2nucproduct_reference.py`:|ν_c| の候補の因子の積。`su2nuc_reference.py`、`su2singular_reference.py`、`su2interpolation_reference.py` を読み込む。もとの場での因子と積、極値の高さが跳ぶ所(2 本の線分)、(+, −) の u_c(3/4) = +1 での単独の因子と積の R、(−, +) の巻かない所での成分 0、(−, +) のつなぎ目のまわりの巻き数。
  浮動小数点の計算で、実行は 30 秒ほど。引数 `long` をつけると、位相が巻く 8 か所、巻かない 2 か所、つなぎ目のまわりの巻き数と積、u_c(0.55) = −1 の所の巻き数も出す(全部で 13〜25 分。そこには、根の残差のほかに assert はない)
- `su2thooft_reference.py`:'t Hooft 線のある格子での (49) の位相。`su2abelian_reference.py`、`cupconvention_reference.py`、`cubical_reference.py`、`su2grid_reference.py`、`su2saddle_reference.py`、`su2interpolation_reference.py` を読み込む。背景場と最小の場、恒等式 F = W − (平坦でない超立方体の和)、16 通りの規約と角の holonomy、248 個の超立方体での位相と式、holonomy をずらしたときの変化、可換でない向きの回転、SU(2) の雑音の中での link 1 本の変更。
  標準ライブラリだけの浮動小数点の計算で、実行は 40 秒ほど。引数 `long` をつけると、16 区間での確かめ、台地 3 通り、γ 4 通りと φ 3 通りも出す(全部で 3〜7 分。そこには assert はない)
- `su2thooftloops_reference.py`:ほかの形の 't Hooft 線の輪。`su2abelian_reference.py`、`cupconvention_reference.py`、`cubical_reference.py`、`su2grid_reference.py`、`su2saddle_reference.py`、`su2interpolation_reference.py` を読み込む。双対格子の歩数の列から作る面、26 配位での 3 つの恒等式(ずらした 2 本の輪、Leibniz の規則、π Pf/L⁴)、Cnf・Mnf・F の値と、鏡映・入れ替え・回転での振る舞い、乱数から作った co-exact な cochain、滑らかな α、閉じた面と帯、輪 C とその回転での SU(2) の関数の位相の和。
  標準ライブラリだけの浮動小数点の計算で、実行は 35 秒ほど。引数 `long` をつけると、SU(2) の関数をさらに 5 つの配位で出す(2 分ほど増える。そこには assert はない)
- `su2thooftversions_reference.py`:可換でない link での 't Hooft 線の輪。`su2thooftloops_reference.py`、`su2axes_reference.py`、`su2abelian_reference.py`、`su2saddle_reference.py`、`cubical_reference.py`、`su2interpolation_reference.py` を読み込む。(49) が使う立方体、線が曲がる所とまっすぐな所での符号、可換な link での 24 通りの平均(分数)、項 K の性質、1 つの超立方体の 96 通り、標準の順序と順序 3 1 2 4 の平坦な和、1 次の式 S1、holonomy を回したときの標準の順序の和(v1.0.7 から、4・8・16 区間)、2 つの閉じた式 D、KA との比較(v1.0.8)、雑音を 4 回半分にしたときの D − S1 と KA − S1(v1.0.9)、s² で割った KA − S1 の、雑音 0.1 と 0.00625 での値(v1.0.10)。
  標準ライブラリだけの計算で、実行は 70 秒ほど。引数 `long` をつけると、96 通りの取り方の全部の和と S を、5 つの配位、線の超立方体の外の link を 1 にした配位、4 通りの回し方で出す(8 区間。部分 h〜k)。v1.0.7 から、輪 C の 4・16 区間、9 通りの回し方での標準の順序の和(8・16 区間。4 つは 32 区間も)、2 通りの回し方での 16 区間の S も出す(l〜n)。v1.0.9 から、輪 C の雑音 0.025 と 0.0125 での S も出す(8・16 区間。o)(2 つめの引数にプロセスの数を渡せる。4 つで、h〜n は 91 分、o の計算は 56 分かかった:別々に走らせたもので、v1.0.9 では全体を走らせ直していない。1 つでは測っていない。そこには assert はない)
- `su2action_reference.py`:instanton を切り取った場の族の Wilson 作用(v1.0.10)。`su2instanton_reference.py`、`su2interpolation_reference.py` を読み込む。大きい instanton(ρ = 2、16⁴)、Q_s が飛ぶ 3 つの大きさでの作用(4⁴、8⁴、12⁴、16⁴。つなぎ目の分、ρ についての傾き)、5 つの位置での ρ = 0.3 から 1.2 の作用(12⁴)、link の中点の ρ → 0 の極限 6/π²、4 本の線分の 7/8 の点での、飛ぶ大きさと作用、超立方体の中心の ρ = 2、5、10 での作用とつなぎ目の分(v1.0.11)。
  浮動小数点の計算で、実行は 50 秒ほど。引数 `long` をつけると、24⁴ での 3 つの値、線分の残りの 12 点、作用が 6/11 になる大きさ、8⁴ で ρ を 0.05 刻みにしたときの増分の最小(v1.0.11)も出す(全部で 3 分ほど。そこには assert がない)
- `su2window_reference.py`:Q_s = 1 で Wilson 作用が 6/11 より下の場(面の中心、ρ = 0.558〜0.609)での、重みと電荷(v1.0.11。v1.0.12〜v1.0.15 で確かめを足した)。`su2weights_reference.py`、`su2action_reference.py`、`su2instanton_reference.py` を読み込む。何もない場の上の整数 1 つの M_ii と、κ = 20 でのその重み(λ = 20、5、1)、ρ = 0.59 での P(Q = 1)(c = 1、0.1、0.01、0.001 と、λ = 5。104 個の向き。c = 1 の値の、2 通りの内挿ごとの内訳)、ρ = 0.59 の場と、超立方体の中心 ρ = 0.92 の場の、W₄ の指数、作用が 6/11 になる ρ(4⁴、8⁴、12⁴)と、4⁴ での作用、ρ = 0.59 で、すべての立方体を Gauss 近似にして、256 個の整数のどれかを 1 つ変える重み(λ = 5 と 20)、ρ = 0.59 で全部を足した P(Q = 1)(Gauss 近似、2 通りの内挿、104 個の向き、整数 1 つの変更。ほかの内挿は、第 1 の内挿からの階数 4 の更新で計算する。c ごとの、何もない場の値との比と、c = 1 での P(Q = −1) も出す)。
  浮動小数点の計算で、実行は 105 秒ほど。引数 `long` をつけると、ρ = 0.554、0.562、0.57、0.58、0.60、0.609、0.62 での P(Q = 1)、ほかの 7 つの場の W₄ の指数、416 個の向きでの ρ = 0.59 の P(Q = 1)、c = 1 での第 2 の内挿の分、ρ = 0.554 での第 1 の内挿だけの値、全部を足した値(表の 8 つの ρ、W₃ を鞍点での値で割ったもの、416 個の向き)も出す(全部で 16 分ほど。そこには assert がない)
- `whitney_reference.py`:直和の持ち上げ `ũ = u u′` と、cochain の段階の Whitney の和の式。(21)、立方格子の上の `z̃ = z + z′ + s′∪s`、逆の順と `δ(s s′)`、
  持ち上げの符号と δη、一般のゲージ変換の後の同論文の持ち上げとの関係((18)、(19))、2 つの直線束。浮動小数点の行列で、比べるのは mod 2 の整数
- `simplexflux_reference.py`:単体の上の Stiefel–Whitney の cochain。`u(wᵀ) = u(w)⁻¹` と脚注 7、5 頂点の複体の上の (23)、120 通りの頂点の順序(branching structure)、
  立方格子の面を対角線で切った 2 つの三角形との一致、四面体の 4 つの面の Θ の和と monopole。浮動小数点の行列で、比べるのは mod 2 の整数。実行に 10 秒ほどかかる
- `fhs_reference.py`:Fukui–Hatsugai–Suzuki の格子の Chern 数との照合。(10)〜(12) の整数の場 n₁₂ と `VillainFromLinks` の flux、磁束 1/3 の 3×3 の Hamiltonian の c̃(−2。t′ を入れて N_B = 15 で −2 と +1)、
  gap の閉じる t′ = 2 − √3 と、ずらした mesh での転移のずれ、模型 (27) の臨界点での |F̃| < π、ずらした mesh での C_L、(16) と s。固有値と固有ベクトルは自前の式。浮動小数点の計算で、比べるのは整数
- `meshcondition_reference.py`:バンド模型の mesh の条件。2 バンドの模型の U(1) の link の Chern 数 C_L と、面の位相が測地四角形の立体角の半分であること、
  C_L が変わる m(L が奇数なら −2cos(π/L)、1 − cos(π/L)、2)、面の像が開いた半球に入るという十分条件、模型 (27) の ν = C_L mod 2、(29) の s の和。浮動小数点の計算で、比べるのは整数
- `geodesic_reference.py`:S² の接束とスピン 1/2 の束で、link が大円の弧に沿った平行移動であること、三角形の Θ が立体角(とその半分)であること、
  乱数の点の凸包の上での s、Euler 数、Chern 数と、θ > π/2 の辺がある割合。凸包は自前の総当たり。浮動小数点の計算
- `tangent_reference.py`:直線束の和に分かれない束の w₁、w₂。射影の像の frame から作った link で、S² の接束(Euler 数 2)、スピン 1/2 の状態の束(Chern 数 1 と、r = 3 にした SO(3) の束)、
  RP² の上の L、それに直交する平面の束 E、接束 L⊗E、E ⊕ L。四面体、八面体、正二十面体とその細分、対蹠点での商。接束の重なりと、三角形分割の細かさ。浮動小数点の行列で、比べるのは整数
- `band_reference.py`:バンド模型の第 2 Stiefel–Whitney 数(Shiozaki–Chen の III 節)。自前の Jacobi 法の固有値と極分解、trial vectors で固定した frame、
  (27)、(28) の模型の ν と mesh の細かさ、2 バンドの模型の Chern 数(U(1) の link)との一致、摂動つきの 8×8 の模型、(29)〜(31) の Whitney の和。実行に 20 秒ほどかかる
- `surface_reference.py`:三角形分割した閉じた面(S²、6 頂点の RP²、7 頂点のトーラス)の上の Stiefel–Whitney の cochain。面の組合せ論と H¹(ℤ₂)、cup 積の和、
  直線束の和の w₁、w₂(Whitney の和の式)、変形で z の和が変わる場所、SO(2) の場の z と Chern 数。ℤ₂ の上の掃き出しは自前。実行に 20 秒ほどかかる
- `swmonopole_reference.py`:O(r) の格子ゲージ場の Z₂ monopole。立方体の 6 つの面の恒等式、Θ の和が 2π より小さい立方体に monopole がないこと(乱数の場と、1 つの立方体の上の探索)、
  ゲージ変換、U(1) への帰着、和がちょうど 2π になる場、δZ/2(W₃ の cochain)。浮動小数点の計算で、実行に 20 秒ほどかかる
- `pinflux_reference.py`:O(r) → Pin⁺(r) の持ち上げ(対数を使わない作り方)と、O(r) の格子ゲージ場の s と z。r = 3 での一致、直線束の和と Whitney の和の式
- `sunflux_reference.py`:PSU(N) の格子ゲージ場の Z_N の 2-cochain。持ち上げ、N = 2 での `so3flux_reference.py` との一致、ゲージ変換、一様な flux、Z₃ monopole
- `so3flux_reference.py`:SO(3) の格子ゲージ場の Z₂ の 2-cochain。SU(2) への持ち上げ、U(1) の整数 mod 2 との一致、ゲージ変換、一様な flux、Z₂ monopole
- `csbulkphase_reference.py`:ねじりのもとでの bulk のモード。G の z についての 2 つの零点 z₁ と 1/z̄₁、gap、対の位相が厳密に q_xδx であること
- `csanomaly_reference.py`:エッジのモードからの重力アノマリー。位相 φ_T(q) と同論文の (6.23)、和から積分を引いた普遍的な項が sgn(k)/12 になること
- `csedge_reference.py`:Chern–Simons–Maxwell 理論のカイラルなエッジのモード。解析接続した核、`M(q)(0,0,1)ᵀ = 0` の解、同論文の (6.20)〜(6.22) との一致、k の符号と進む向き
- `csbulk_reference.py`:Chern–Simons–Maxwell 理論の bulk。`det′ M = β² λ G` の恒等式、分配関数の閉じた式、軸に沿った厳密な減衰の因子 ρ、絡みの位相の補正との比較。実行に 30 秒ほどかかる
- `chentata_reference.py`:arXiv:2106.05274 の (51)、(52) を式どおりに実装した Grassmann 積分が、測度の 2 つの規約のそれぞれで
  `GuWenGrassmannSign`(周期的、または境界条件 (−1)^L)に等しいこと、同論文の (48)〜(50)。
  arXiv:1902.06756 の (82)、(83) を式どおりに実装したものが `GuWenGrassmannSign` に等しいこと
