# Marker Workbench

[![CI](https://github.com/light-suzuki/MarkerWorkbench/actions/workflows/ci.yml/badge.svg)](https://github.com/light-suzuki/MarkerWorkbench/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/light-suzuki/MarkerWorkbench?sort=semver)](https://github.com/light-suzuki/MarkerWorkbench/releases)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)


CDS/エキソン、シーケンスプライマー、CAPS設計に絞ったWindows GUI。 | A focused Windows GUI for CDS/exon, sequencing-primer, and CAPS marker workflows.

This is a source-level focused distribution of
[Gene Research / Sequence Workbench](https://github.com/light-suzuki/Gene-research).
Unrelated top-level UI panels are removed; this is not the full application with
hidden tabs.

## エキソンを増幅する設計とCAPS判定をつなぐ / From an exon to a marker assay

CDS・エキソンを基準にした増幅候補、シーケンス用アンプリコン、CAPS候補を同じ画面系で扱います。制限酵素で切断できる位置を見つけたら、実際に増幅する範囲と照らして予測断片を読みます。電気泳動での判別には、観察する断片の長さと分離条件も関わります。

Inspect CDS/exon amplification candidates, sequencing amplicons and CAPS candidates in the same focused workbench. Interpret a restriction site in the context of the amplified interval. Fragment sizes and gel resolution determine which predicted patterns can be distinguished.

## Features / 機能

- Design CDS/exon amplification candidates
- Design sequencing amplicons
- Generate CAPS marker candidates and export reports

## Requirements / 必要条件

- Windows 10 or 11
- WSL2 Ubuntu
- Node.js 20+ on Windows
- WSL packages: Python 3, `python3-venv`, Primer3 and NCBI BLAST+, and `netcat-openbsd`
- Your own genome/BLAST database where the workflow requires one

Windows版Primer3は使用しません。Primer3を使う機能はWSL版だけをサポートします。

## Install and start / 導入と起動

```powershell
wsl --install -d Ubuntu
wsl -d Ubuntu -- bash -lc "sudo apt update && sudo apt install -y python3 python3-venv ncbi-blast+ primer3 netcat-openbsd"
git clone https://github.com/light-suzuki/MarkerWorkbench.git
cd MarkerWorkbench
.\start_windows.bat
```

The launcher installs exact frontend dependencies with `npm ci`, creates the
backend virtual environment at `~/.sequence_workbench/venvs/bioapi` in WSL,
starts FastAPI on port 8000 and the UI on port 5173, then opens the browser.

初回は依存関係を導入します。backendはWSL、frontendとブラウザはWindowsで動きます。

Stop:

```powershell
.\stop_windows.ps1
```

## Register your own BLAST database / 手持ちDBの登録

Store data outside the cloned repository:

```bash
mkdir -p ~/.sequence_workbench/blast_databases
makeblastdb -in ~/sequence-workbench-data/my_genome.fa -dbtype nucl \
  -out ~/.sequence_workbench/blast_databases/my_genome
```

Reload the app and select `my_genome`. To use another index directory, set
`BLAST_DATABASES_DIR` in `.env.wsl` and restart the backend.

WSLの既定フォルダに索引を作成し、画面を再読み込みします。
別の場所を使う場合は、`.env.wsl` の `BLAST_DATABASES_DIR` に索引のあるフォルダを指定して再起動します。

## Optional paths / 任意設定

```powershell
Copy-Item backend\bioapi\.env.wsl.example backend\bioapi\.env.wsl
```

Use Linux paths in `.env.wsl`. Windows paths such as `C:\data` are rejected.

## Verify / 検証

```powershell
npm --prefix frontend\workbench ci
npm --prefix frontend\workbench run typecheck
npm --prefix frontend\workbench run build
npm --prefix frontend\workbench audit --audit-level=moderate
.\start_windows.bat
Invoke-RestMethod http://127.0.0.1:8000/health
.\stop_windows.ps1
```

## Troubleshooting / トラブルシュート

- Startup logs: `.runtime\backend.error.log`, `proxy.error.log`, and `frontend.error.log`
- Primer3: run `wsl which primer3_core`
- BLAST+: run `wsl which blastn`
- Missing DB: check the WSL index directory and `BLAST_DATABASES_DIR`, then reload the app
- Port conflict: stop the exact process using 5173 or 8000
- Do not install or configure Windows-native Primer3

## Clean removal / 完全削除

Run `stop_windows.ps1`, then delete the clone. The WSL environment in
`~/.sequence_workbench/venvs/bioapi` and local database files may be shared by
other Workbench installations. Check their use and back up research data before
removing any of those files.

No user genome, accession, sequence, private path, credential, or result is
bundled. The app does not delete user data automatically.

## License and contributors

MIT License. See [CONTRIBUTORS.md](CONTRIBUTORS.md) for project and AI-assistance
credits.
