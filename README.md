# lab-pcb-crosstalk-guard

PCB の「隣の信号にカブってる」を、自作の小さな 2D FDTD（Yee 格子 Maxwell ソルバ）で見てみる実験ノートです。
4 通りの配線パターン（ガードなし / 疎い via 柵 / 密な via 柵 / 連続 GND 壁）で、aggressor から victim にどれくらい漏れるかをサーモグラフィー風のヒートマップで比較しました。

可視化はスミスチャートのような専門記法を使わず、`inferno` カラーマップの電界強度 |Ez| マップと、victim トレース上の Ez 時間波形だけで揃えています。PCB 初学者でも「ここで何が起きているか」が絵で伝わるところを狙いました。

連作シリーズ **`lab-pcb-physics`** の第 2 本です（第 1 本は [lab-pcb-fdtd-corners](https://github.com/logicia32/lab-pcb-fdtd-corners) で 90 度コーナーの都市伝説を確かめました）。

## 何を確かめる

- 2 本並走の信号は、本当に隣にカブるのか
- 間に GND ガードトレースを 1 本入れると、どれくらい抑えられるのか
- via fence の間隔を変えると挙動はどう変わるのか（疎い柵と密な柵）
- 「囲めば囲むほど良いのか」── 連続 GND 壁との差をどう見るか

## 動かす

Python 3.11+ と uv（または pip）があれば手元で動きます。実機・有償ツールは不要です。

```bash
git clone https://github.com/logicia32/lab-pcb-crosstalk-guard
cd lab-pcb-crosstalk-guard
uv sync     # または: pip install -e .

# 4 通りのシナリオを順に走らせて画像と GIF を出す
python scripts/run_crosstalk.py
```

`outputs/` に以下が生成されます：

| ファイル | 中身 |
|---|---|
| `intensity_bare.png` | ガードなし、定常状態の電界強度マップ |
| `intensity_fence_sparse.png` | 疎い via 柵（4 mm 間隔）の 〃 |
| `intensity_fence_dense.png` | 密な via 柵（1.2 mm 間隔）の 〃 |
| `intensity_solid.png` | 連続 GND 壁の 〃 |
| `compare.png` | 4 通りを並べた比較図 |
| `ez_*.gif` | 各構成の時間発展アニメーション |
| `victim_probe.png` | victim トレース上の Ez 時間波形（4 線オーバーレイ） |
| `coupling_summary.txt` | 各構成の最大結合量（aggressor 比、dB） |

ベンチ目安: ノート PC（Intel Core i5 相当）で 4 通り合計 5〜10 分くらいです。

## 結果（手元での計測値）

aggressor 上の最大 |Ez| を 0 dB として、victim 上の最大 |Ez| を相対表現したものです。

| 構成 | 最大結合量 |
|---|---|
| ガードなし | -0.4 dB（ほぼフル結合） |
| 疎い via 柵（4 mm） | -5.5 dB |
| 密な via 柵（1.2 mm） | -19.7 dB |
| 連続 GND 壁 | -43.5 dB |

via 柵の間隔を狭めるほど結合が落ち、連続壁が一番強い、という素直な結果になりました。
ただし「絶対 dB の値そのもの」は 2D 近似と格子サイズに依存します。本記事の主眼は「どれくらいの差で並ぶか」の定性比較です。

## 構造

```
src/
  fdtd.py            # 2D FDTD ソルバ本体（TM-z, Yee 格子, 簡易吸収境界）
  geometry.py        # aggressor / victim / GND ガード / via fence の配置
  source.py          # ガウシアン励振パルス
scripts/
  run_crosstalk.py   # 4 通り走らせて PNG / GIF / time-series を保存
tests/
  test_geometry.py   # ジオメトリ生成の sanity チェック（9 件）
```

テストは `pytest` で走ります（`pip install pytest` 後 `python -m pytest tests/`）。

## 正直に書いておく限界

- 2D シミュレーションです。**via は本来 PCB の z 方向（基板裏の GND プレーンへの接続）に貢献**しますが、ここでは 2D 平面内の「PEC ドット」として近似しています。via 柵の効果を「定性的に」見るには十分ですが、3D 効果（プレーン裏面リターン経路、層間結合）は捕捉できません。
- aggressor の励振は単発のガウシアンパルスです。実機の高速デジタル信号のような周期パターンや位相シフトの効果は別途検討が必要です。
- 実機検証はこのリポジトリには含まれません。シミュ主体の実験ノートです。
- 結合量の絶対 dB は格子サイズと吸収境界の質に依存します。傾向比較を主目的としてください。
- 連作の第 2 本です。インピーダンス整合と反射波の話題は次回（`lab-pcb-impedance-anim`）で扱う予定です。

## 関連記事

Zenn に解説記事を書いています（公開後リンクを追記します）。
連作シリーズ `lab-pcb-physics` の第 2 本です：

- 第 1 本: [90 度の角を曲がると電子は飛び出すのか](https://github.com/logicia32/lab-pcb-fdtd-corners)
- 第 2 本: 隣の信号と GND（このリポ）
- 第 3 本: インピーダンス整合（予定）

## ライセンス

MIT License. © 2026 K. NISHIMURA
