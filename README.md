# Nays2DH

iRIC ソルバ Nays2DH のソースコードとビルド定義。

## ディレクトリ構成

```
.
├── CMakeLists.txt      # ビルド定義
├── src/
│   └── Nays2DH.f90     # ソルバ本体
└── solver/             # iRIC ソルバ定義 (配布物に同梱されるソース)
    ├── definition.xml
    └── translation_ja_JP.ts
```

ビルドすると `dist/` (任意の prefix) に実行ファイルと `solver/` の中身が
まとめて配置される。これをそのまま terracoupler のソルバディレクトリに
配置すれば導入完了。

## 依存

- CMake 3.16 以上
- OpenMP 対応 Fortran コンパイラ (ifort / ifx / gfortran)
- [iricmilib](../iricmilib/) (`iricmi::iricmi` ターゲットを公開する CMake パッケージ)

## ビルド手順

```sh
cmake -S . -B build -Diricmilib_DIR=<iricmilib のインストールパス>
cmake --build build --config Release
cmake --install build --prefix dist
```

`dist/` の中身:

- `Nays2DH` (Linux) または `Nays2DH.exe` (Windows)
- `definition.xml`
- `translation_ja_JP.ts`

## 注意

- `solver/definition.xml` の `executable` 属性は `Nays2DH.exe` (Windows 配布前提)。
  Linux で動かす場合は配置先で扱いを調整すること。
- `src/Nays2DH.f90` は Shift-JIS / CRLF。エディタの自動変換に注意。
