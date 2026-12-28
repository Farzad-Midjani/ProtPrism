# ProtPrism

ProtPrism is a local, interactive explorer for understanding how protein language models represent and generate amino-acid sequences. It combines sequence-level predictions with mechanistic traces of attention, residual representations, MLP activity, routing, and targeted interventions.

The application runs its inference engine locally. Model files are downloaded only when a checkpoint is first selected, then reused from a local cache. The browser interface is served by a local Python HTTP server and does not require a hosted application account.

## What you can do

- Load a protein sequence, including the bundled Trp-cage example.
- Inspect per-residue representations, model predictions, attention heads, and layer summaries.
- Follow attention and residual information flow with direct, rollout, and outgoing views.
- Compare attention matrices, head profiles, value directions, and MLP activations.
- Mask residues in bidirectional models and measure the resulting prediction changes.
- Query causal models at a site using only the prefix available to the model.
- Run sequence scans, generation, temperature sweeps, and prediction traces.
- Compare model distributions and residue-level effects across checkpoints.
- Examine contact-style matrices and optional structure-reference comparisons.
- Export analysis arrays, tables, and generated reports from the interface.


## Requirements

- 64-bit CPython 3.10–3.14. Python 3.12 is recommended.
- A supported operating system with a current web browser.
- Internet access for the first download of each checkpoint.
- Enough disk space for the selected checkpoint and its cache. Larger checkpoints can require several gigabytes.
- CPU execution is supported. A compatible CUDA installation can improve performance when available.

The pinned Python dependencies are listed in `requirements.txt` and include PyTorch, Transformers, NumPy, SciPy, Hugging Face Hub, tokenizers, safetensors, and `uv`.

## Installation

From the project directory, create and activate a virtual environment:

```bash
python -m venv .venv
```

On macOS or Linux:

```bash
source .venv/bin/activate
```

On Windows PowerShell:

```powershell
.venv\Scripts\Activate.ps1
```

Install the pinned dependencies:

```bash
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

If the files in your checkout retain their uploaded suffixes, use `requirements.txt` and the corresponding filenames shown in the repository layout below.

## Start the application

Run the local server without opening a browser automatically:

```bash
python app.py --headless
```

Open the printed `http://127.0.0.1:...` URL in a browser. The server binds to localhost and uses a request header and origin check for local API calls.

On startup, ProtPrism prepares its runtime environment and reports the selected device. The first model load downloads the checkpoint files listed in `catalog.json`, verifies their SHA-256 values, and stores them below the ProtPrism cache. Set `PROTPRISM_HOME` to choose another cache directory:

```bash
PROTPRISM_HOME=/path/to/protprism-cache python app.py --headless
```

On Windows PowerShell:

```powershell
$env:PROTPRISM_HOME = 'D:\protprism-cache'
python app.py --headless
```

## Typical workflow

1. Start the server and open the local URL.
2. Select a model in the model panel and choose **Load model**.
3. Enter a protein sequence or begin with the Trp-cage example.
4. Use **Trace** to inspect the sequence-level result and per-site evidence.
5. Use **Layer** and **Flow** to examine representations and information paths.
6. Use **Matrices** and **MLP** to investigate attention, value directions, and feed-forward activity.
7. Use **Predict** for masking, prefix queries, scans, generation, or temperature sweeps.
8. Use **Compare**, **Edge**, **Contacts**, or **Fold** when the selected model and input support those analyses.
9. Export the displayed arrays, tables, or report for later analysis.

### Views

| View | Purpose |
| --- | --- |
| Trace | Sequence-level trace and per-site evidence |
| Model | Checkpoint metadata, tokenizer, dimensions, and runtime state |
| Layer | Layer-wise representations and summary statistics |
| Flow | Attention/residual information flow and rollout paths |
| Matrices | Attention and value/projection matrices |
| MLP | MLP activation profiles and biological-separation summaries |
| Predict | Masked, causal-prefix, scan, generation, and temperature analyses |
| Compare | Side-by-side model or intervention comparisons |
| Edge | Targeted source-to-receiver attention or edge tests |
| Contacts | Contact-style scoring and matrix evaluation |
| Params | Model parameters and architecture details |
| Fold | Optional structure-reference and geometry comparisons |

## Available checkpoints

The exact revisions, dimensions, download sizes, and integrity hashes are maintained in `catalog.json`. The catalog currently includes the following families.

| Checkpoint family | Model type | Notes |
| --- | --- | --- |
| ESM-2 8M | Bidirectional masked model | Good CPU starting point. Supports masked-residue, attention, MLP, and contact-head exploration. |
| MolCrawl GPT-2 | Causal decoder | Predicts the next amino acid from the prefix through a selected site. |
| ProtGPT3 112M Base | Causal mixture of experts | Useful as a base-model comparison checkpoint. |
| ProtGPT3 112M DPO | Causal mixture of experts | Routes each position through two of eight experts. |
| RITA Small | Causal decoder | Compact autoregressive model with a boundary token convention. |
| RITA Medium | Causal decoder | Larger 24-block RITA checkpoint. |

Model support is architecture-aware. Tokenization, boundary tokens, causal direction, routing statistics, and available analyses can differ between checkpoint families. Follow the notes shown in the model panel and in `catalog.json`.

## Command-line modes

The main launcher accepts additional operational modes used for preparation and verification. Run `python app.py --help` if a help mode is added in your checkout, or inspect the launcher for the exact local options.

Common modes include:

```bash
python app.py --headless       # serve the UI without opening a browser
python app.py --prepare        # prepare the runtime environment
python app.py --check          # run local checks and write a check report
python app.py --causal         # run causal-model checks
python app.py --report PATH    # write a report to PATH when supported
```

The build script creates a desktop bundle with PyInstaller and uses `uv` to prepare its build environment:

```bash
python build.py
```

The resulting bundle is placed in `dist/`.

## Data, cache, and reproducibility

- Checkpoints are downloaded from the pinned repository revisions in `catalog.json`.
- Downloaded files are checked against the catalog's SHA-256 values.
- Model weights and generated runtime data are not committed to the repository.
- Keep the selected model revision, input sequence, site, direction, temperature, and analysis mode with any exported result.
- Results can depend on the selected device, precision, model family, and tokenizer convention.
- The bundled `reference.json` contains the Trp-cage reference ensemble used by the optional structure views.

## Repository layout

```text
app.py          Local HTTP server, browser launcher, and job dispatch
engine.py       Line-oriented inference-process entry point
config.py       Cache paths, model metadata helpers, and amino-acid constants
biology.py      Sequence descriptors and biological summary calculations
utils.py        Downloads, SHA-256 verification, subprocess helpers, and status output
models.py       Tokenization, checkpoint loading, and architecture adapters
analysis.py     Attention, representation, intervention, routing, and contact analyses
references.py   Optional structure-reference retrieval and comparison helpers
operations.py   Trace, probe, scan, generation, comparison, and sweep jobs
catalog.json    Pinned checkpoint manifest and integrity hashes
reference.json  Bundled Trp-cage reference ensemble
index.html      Browser interface markup
style.css       Browser styling
atlas.js        Browser interaction, charts, and view logic
atlas.svg       Application icon
build.py        PyInstaller build script
requirements.txt Python dependency pins
```

## Troubleshooting

### The browser does not open

Start with `--headless`, copy the printed localhost URL, and open it manually. A browser is optional for the server itself.

### A model download fails

Check network access, remove only the incomplete file from the ProtPrism cache, and retry. Do not edit the SHA-256 values in `catalog.json` to bypass verification.

### The process runs out of memory

Start with ESM-2 8M, shorten the sequence, close other model processes, or use a machine with more available RAM. Larger causal and mixture-of-experts checkpoints require substantially more memory.

### A sequence is rejected

Use uppercase one-letter amino-acid codes and remove whitespace or unsupported characters. Some checkpoints have vocabulary-specific restrictions, such as the RITA models' handling of `X`.

### GPU execution is unavailable

The application can run on CPU. Confirm that the installed PyTorch build matches the intended accelerator and that the device is visible before selecting a larger checkpoint.

## Development notes

The project is intentionally split into purpose-named modules so the inference implementation can be tested and reused outside the browser interface. Keep model-specific behavior in the adapters and catalog metadata rather than hard-coding checkpoint assumptions in the UI.