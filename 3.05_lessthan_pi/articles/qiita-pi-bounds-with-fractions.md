# Pythonの分数演算で円周率を上下から挟む ── 東大入試の「π > 3.05」から

2003年度の東京大学前期・理系数学第6問では、$`\pi>3.05`$ を示すことが求められた。別解を調べていて「同じ図形の構成で上限も出せるか」が気になったので、ここでは $`\pi>3.05`$ に加えて $`\pi<3.2`$ も確かめる。円周上の6点から、Python標準ライブラリの `Fraction` で上下限を求める。[問題の出典](https://archive.nex-tudy.com/univ/u-tokyo/2003/early/s/g/math/6/)

## 同じ6点で二つの面積を作る

半径25の四分円に、次の点を角度順に取る。

| 点 | 座標 |
|---|---:|
| $`P_0`$ | $`(25,0)`$ |
| $`P_1`$ | $`(24,7)`$ |
| $`P_2`$ | $`(20,15)`$ |
| $`P_3`$ | $`(15,20)`$ |
| $`P_4`$ | $`(7,24)`$ |
| $`P_5`$ | $`(0,25)`$ |

$`7^2+24^2=15^2+20^2=25^2`$ なので、全点が同じ円周上にある。隣り合う点を弦で結び、原点と合わせると、四分円に内接する多角形ができる。同じ点で接線を引くと、外側にも多角形ができる。[整数座標による内接多角形の出典](https://mathlog.info/articles/WECbvCftIyuuZr76nz8L)

![弦で結ぶ緑の内接多角形と、接線でできる茶色の破線の外接多角形の間に四分円の円弧がある](https://raw.githubusercontent.com/okamasaya/Sci_Calc/04c1677865e217ad29c7a422cc990cef83f0efcb/3.05_lessthan_pi/assets/inscribed-and-tangent-polygons.png)

隣接する点を $`P=(a,b)`$、$`Q=(c,d)`$ とする。$`D=ad-bc`$、$`S=ac+bd`$ のとき、原点と弦で作る内側の三角形の面積は $`D/2`$。接線の交点と原点で作る外側の四角形の面積は $`625D/(625+S)`$。この二つを隣接する5組について足す。[接線の交点と面積の式の導出](https://github.com/okamasaya/Sci_Calc/blob/04c1677865e217ad29c7a422cc990cef83f0efcb/3.05_lessthan_pi/proofs.md#4-ピタゴラス点を結び同じ点で接線を引く)

## Pythonで分数のまま計算する

`Fraction` に整数の分子と分母を渡すと、途中の面積も最後の比較も有理数のまま扱える。Python 3.12で実行を確認した。

```python
from fractions import Fraction

radius_squared = 25**2
points = [(25, 0), (24, 7), (20, 15), (15, 20), (7, 24), (0, 25)]
assert all(x*x + y*y == radius_squared for x, y in points)

inner_area = Fraction(0)
outer_area = Fraction(0)

for (a, b), (c, d) in zip(points, points[1:]):
    determinant = a*d - b*c
    dot_product = a*c + b*d
    assert determinant > 0

    inner_area += Fraction(determinant, 2)
    outer_area += Fraction(
        radius_squared * determinant,
        radius_squared + dot_product,
    )

lower = 4 * inner_area / radius_squared
upper = 4 * outer_area / radius_squared

print(f"inner_area = {inner_area}")
print(f"outer_area = {outer_area}")
print(f"{lower} < pi < {upper}")

assert Fraction(61, 20) < lower < upper < Fraction(16, 5)
```

実行結果は次のとおり。

```text
inner_area = 965/2
outer_area = 38125/77
386/125 < pi < 244/77
```

四分円の面積は $`625\pi/4`$ なので、なぜこの出力が上下限になるかは、面積の大小関係で説明できる。

```math
\frac{965}{2}<\frac{625\pi}{4}<\frac{38125}{77}
\quad\Longrightarrow\quad
\frac{61}{20}<\frac{386}{125}<\pi<\frac{244}{77}<\frac{16}{5}.
```

つまり、不等式の向きは図形から決まり、閾値との分数の比較はPythonで確かめられる。

## ほかの道具では、どうやって下限を作るか

- **逆正弦の級数**では、$`\arcsin(1/2)=\pi/6`$ の最初の二項を取る。残りの項が正なので、$`\pi>25/8`$ が得られる。[逆正弦の導出](https://github.com/okamasaya/Sci_Calc/blob/04c1677865e217ad29c7a422cc990cef83f0efcb/3.05_lessthan_pi/proofs.md#5-逆正弦のマクローリン展開)
- **ゼータ関数の特殊値**では、$`\pi^4/90=\zeta(4)>1`$ から $`\pi^4>90>3.05^4`$ が得られる。フーリエ解析からの導出もある。[特殊値の導出](https://github.com/okamasaya/Sci_Calc/blob/04c1677865e217ad29c7a422cc990cef83f0efcb/3.05_lessthan_pi/proofs.md#17-ゼータ関数の特殊値)
- **固定端の弦**では、最低モードに対応する固有値が $`\pi^2`$ になる。ラグランジュ乗数と試行関数を使うと、$`\pi<\sqrt{10}`$ という上限も得られる。[弦の振動による上下限](https://github.com/okamasaya/Sci_Calc/blob/04c1677865e217ad29c7a422cc990cef83f0efcb/3.05_lessthan_pi/proofs.md#21-固定端の弦の固有値)

多角形では、円周上の点を選ぶと弦と接線の両方が決まる。下限から上限へ問いを広げたことで、同じ座標を別の計算にも使えた。級数や固有値で同じ閾値を調べると、今度は「何を根拠に打ち切れるか」が見えてくる。一行の問題から、ここまで計算の入口が増えたことが面白い。

[別解21ルートの一覧と導出](https://github.com/okamasaya/Sci_Calc/blob/04c1677865e217ad29c7a422cc990cef83f0efcb/3.05_lessthan_pi/proofs.md) · [分数で検算するPythonスクリプト](https://github.com/okamasaya/Sci_Calc/blob/04c1677865e217ad29c7a422cc990cef83f0efcb/3.05_lessthan_pi/verify_bounds.py)
