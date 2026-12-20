# Human lymph node study · version 19

**Lymphverve was created by Hyeonjun Jeon (KAIST).**

## Start on Windows x64

1. Extract the entire portable ZIP under `D:\2_`. Keep the folder named `Lymphverve` intact. Use a drive with room for several GB of H5AD files and intermediate data. The Tabula file alone needs 4,086,623,268 bytes. Peak memory and runtime on the large files have not been measured.
2. Open **Lymphverve\Run-D.cmd**. This uses the bundled Python and Node.js. A new, separate `D:\2_\Lymphverve-v19` folder holds all study data. The first run needs HTTPS access to `datasets.cellxgene.cziscience.com` and any official download redirects. No account, system installation or upload is required by the launcher.
3. Watch **status.json**. Open **tabula-report.html**, **hca-report.html** or **immune-report.html** when each is complete. **LN-results.zip** holds the aggregate tables and reports for completed cohorts from this invocation. Each `across-seeds.json` lists passing, failing and unevaluable seeds for every endpoint. Check the status inside that ZIP against the current status, especially after restarting. Missing studies and incomplete runs are reported explicitly.
4. Open **Lymphverve-Human.html** in the extracted application and choose **Load human cells**. Select `cohorts\<study>\<fingerprint>\cohort.json` from the study folder. The viewer starts a new live model with these measured cells. The reports summarize the seven-day batch experiments. Opening the viewer alone starts with the separate metadata demonstration.

Reopen the launcher after a network or process interruption. A partial download can resume if the server supplies a strong ETag and a matching byte range. Completed seeds are reused only after checking file digests for all 31 sample times, the run ledger and starting cohort map. A seed interrupted midway restarts from time zero. Preserve the original folder for comparison when changing versions.

**Data handling.** All files stay local. `original` holds the downloaded H5ADs. The private `observations.csv.gz` holds original cell identifiers. `LN-input-<study>.zip` is available after preparation, even before simulation. It contains normalized marker values for each cell, source row numbers, pseudonymous donor codes, expression graph information, audit and source digests. Treat it as cell-level research data. Check the study terms before sharing. The smaller `LN-results.zip` omits cell-level input and the original H5AD. Neither archive is sent automatically.

## Evidence and study design

**The full studies are pending acquisition.** This release was built in a cloud environment that denied access to the original asset hosts. The numbers in the table are catalog counts before filtering. They are unsuitable as study results. See the [source catalog](v18/catalog.json), [Tabula metadata and archived API reference](v19/tabula.json) and [cohort methods](DIRECT_RNA.md).

| Study | H5AD distributed by CELLxGENE | Catalog rows | Analysis unit |
|---|---|---:|---|
| tabula | [Tabula Sapiens LN](https://datasets.cellxgene.cziscience.com/6dd28080-1d36-4905-8b44-a9954a4438a2.h5ad) | 129,062 | Separate tissue export with six listed donors, all rows flagged secondary |
| hca | [Xu et al. HCA lymph node integration](https://datasets.cellxgene.cziscience.com/19dd2dfa-c149-4980-8f03-76eed57cf9fb.h5ad) | 124,440 | Separate harmonized LN cohort |
| immune | [Domínguez Conde et al. HCA cross-tissue study](https://datasets.cellxgene.cziscience.com/09a381ce-feaf-48c8-a928-58f6768f4265.h5ad) | 329,762 | Retain only primary normal human LN observations from the multi-organ study |

These are study-specific processed releases. Identity with the [Tabula HCA project](https://data.humancellatlas.org/explore/projects/10201832-7c73-4033-9b65-3ef13d81656a) and [immune HCA project](https://data.humancellatlas.org/explore/projects/04e4292c-f62f-4098-ae9b-fd69ae002a90) native deposits remains unverified. No cohorts are concatenated. The all-organ Tabula release is excluded to avoid duplicate sampling. The CELLxGENE primary flag describes representation across releases. Raw counts may still be present on secondary rows. For this Tabula file the importer checks the release name, file size, 129,062 rows, 60,606 features, raw matrix and secondary flags. The first SHA-256 identifies local bytes for reuse. It cannot prove publisher authenticity on its own.

Each retained cell contributes its own observed marker vector. The full count matrix stays in the original file. A [GENCODE 48 ID lookup](v14/human-panel.json) covers all 151 markers for Ensembl-only input. If both X and Y copies of P2RY8 appear, the panel omits that symbol and records both IDs in `ambiguousMarkers`. Both remain in the full library total. Coarse atlas labels alone may leave GC B, Tfh, Tfr, FDC and FRC subtypes unresolved. The importer checks compatible, explicit fine annotations, reports inconsistent calls and counts the labeled cells per program. The graph, root checks, missing pseudotime and donor sensitivity are documented in [Direct RNA](DIRECT_RNA.md#observation-and-trajectory-rules). Pseudotime is a relative expression coordinate. Simulated movement, subsequent expression changes, entries and divisions are model predictions.

Each cohort runs separately for 10,080 simulated minutes per seed (301, 302, 303), with no external antigen challenge. The tracer is passive. A spatial reference guides initialization. Dissociated cells have inferred 3D positions. Simulated trajectories cannot establish physical preservation in the donor. Seeds measure simulation variability within an input cohort. They do not represent independent patients.

* **Homeostasis** requires both resident count and volume within 90–110% of baseline at every six-hour checkpoint on days 5–7 and absolute fitted drift at most 2% of baseline per day. Read B and T balances separately in `lineage.csv`.
* **B follicles, T zones and GC** use connected regions in material coordinates relative to the starting map. Matching uses one-to-one assignment and IoU of at least 0.25. At each late checkpoint Dice must reach 0.50 and at least half the initial foci must match. The multiple-follicle endpoint also requires two matched foci at every checkpoint. This tests overlap with baseline, without tracking intervening mergers between samples.
* **Missing evidence** yields `unavailable` when no qualifying region exists initially or fewer than two B foci can be evaluated for the multiple-follicle test. A missing annotation cannot establish biological absence. A stable count of a modeled stromal population without turnover does not establish stromal homeostasis. A seven-day model result cannot establish long-term physiological stability.

## Run from source

Use Python 3.11+ and Node.js 22.12+ in the repository. Select a separate working directory if necessary. The default on macOS and Linux is `private/v19`. Windows uses the D drive path above. To prepare without simulation, append `--prepare-only`. To limit acquisition, append for example `--studies tabula hca`. If official files were obtained separately, put the version-named H5ADs in the working directory's `original` subfolder.

```sh
python -m pip install -r v14/requirements.txt
python v19/study.py
```

For other investigator-supplied H5ADs use the [local importer](DIRECT_RNA.md#run-on-windows-or-macos). Use a virtual environment and install `anndata` separately for the Python fixture tests. Run `python v19/test_study.py` and `npm test` for software checks.

## Rebuild the portable ZIP

Use a clean checkout and run `npm ci` and `npm run build:human`. Place the [Python x64 package](https://api.nuget.org/v3-flatcontainer/python/3.13.17/python.3.13.17.nupkg) and [Node.js x64 archive](https://nodejs.org/dist/v24.22.3/node-v24.22.3-win-x64.zip) in `.cache/v19/win` as `python.zip` and `node.zip`. Obtain the wheels and package with the following commands.

```sh
python -m pip download --only-binary=:all: --platform win_amd64 --python-version 313 --implementation cp --abi cp313 --dest .cache/v19/wheels numpy==2.3.5 scipy==1.18.1 pandas==2.3.3 h5py==3.16.0 pytz==2026.6 python-dateutil==4.0.0 tzdata==2026.6
python v19/package.py Lymphverve-v19-windows-x64.zip
```

The builder verifies every runtime archive against [the lock file](v19/windows-lock.json) and uses Git HEAD for source. Bundled Python, Node.js and wheels retain their upstream licenses. External datasets retain their own study terms. No private H5AD enters the portable ZIP.
