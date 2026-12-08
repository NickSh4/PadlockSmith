# Lab setup: getting Padlock Probe Designer running

For lab members with access to the private repository. Takes about 15 minutes
the first time.

> **This repository is private and pre-publication.** Don't fork it to a
> public account, upload it elsewhere, or share probe sequences from
> `validation/` outside the lab.

## 1. One-time installs

| What | Windows | macOS |
|---|---|---|
| Git | <https://git-scm.com/download/win> (defaults are fine) | `xcode-select --install` |
| Python ≥ 3.11 | Miniconda: <https://docs.conda.io/en/latest/miniconda.html> | same |
| GitHub account | <https://github.com/signup> (send your username to Nick) | same |

You'll get an email invitation to the repository. Accept it before cloning.

## 2. Get the code

Clone somewhere **outside** OneDrive, Dropbox or iCloud. Sync clients
corrupt git repositories.

```bash
# Windows (PowerShell)
mkdir C:\dev; cd C:\dev
# macOS
mkdir -p ~/dev && cd ~/dev

git clone https://github.com/NickSh4/PadlockSmith.git
cd PadlockSmith
```

The first time, git opens a browser window to sign in to GitHub. That's it.
No tokens to copy.

## 3. Create an environment and install

```bash
conda create -n padlock python=3.11 -y
conda activate padlock
pip install -e ".[dev]"
```

Check the install:

```bash
python app.py --headless    # every module should say OK
pytest -q                   # all tests should pass
```

## 4. Run it

```bash
conda activate padlock
python app.py               # opens http://127.0.0.1:8080
```

Check a probe list before ordering, whether or not this tool made it:

```bash
python tools/padlock_qc.py my_probes.csv --protocol KOD
```

### BLAST+ (required before ordering KOD or T4RNL2 probes)

With 15-nt arms the k-mer check cannot catch off-targets, so BLAST is the only
transcriptome-wide check, and KOD and T4RNL2 expression and mutation panels cannot be
ordered until the design was run with BLAST. Without BLAST+ the designs still run, but
specificity shows as unknown. SCRINSHOT and genotyping panels only get a warning.

1. Install NCBI BLAST+ from
   <https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/> (Windows:
   the `win64` installer; macOS: `brew install blast`), make sure its `bin`
   folder is on PATH, and restart the app.
2. Download a transcript FASTA **from the same source your project designs
   from**: RefSeq RNA (`*.rna.fna.gz` under
   <https://ftp.ncbi.nlm.nih.gov/refseq/>) for NCBI RefSeq projects, or
   Ensembl cDNA (<https://ftp.ensembl.org/pub/current_fasta/>) for Ensembl
   projects. Unzip it. With a mismatched source every probe shows off-targets
   on its own gene; the app warns you if that happens.
3. In the project's **Design** tab, open **Specificity · BLAST+**, paste the FASTA path,
   click **Build**, and tick **Run BLAST on design (expression and mutation panels)**. Building takes a few minutes once;
   a design run with BLAST takes minutes longer than without.

## Before you order

- For KOD and T4RNL2 the specificity score is not meaningful. Run BLAST against the full
  transcriptome (see above). It is required.
- Check paralogs and pseudogenes yourself. Make sure no two genes in a panel share a site.
- Probe choice is not optimised for junction position, so pick several probes per gene.
- Supply real barcodes.
- Open the plate order file and check the rN notation and the settings before you submit
  it to IDT.

## 5. Getting updates

```bash
git pull
pip install -e ".[dev]"     # only needed if dependencies changed
```

## 6. Making changes

`main` is the version everyone uses. Don't commit to it directly.

```bash
git switch main && git pull
git switch -c fix/short-description     # new branch for your change
# ...edit, then:
pytest -q
git add -A
git commit -m "Explain what changed and why"
git push -u origin fix/short-description
```

Then open the link git prints to create a **pull request**. Fill in the
checklist; Nick reviews and merges.

Branch prefixes: `fix/` for bugs, `feat/` for new features, `preset/` for
protocol parameter changes, `docs/` for documentation.

**Changing a preset** (`presets/default_presets/*.json`) changes every probe
the lab designs with that protocol. Say in the pull request what changed in
the bench protocol that justifies it.

## Reading the documentation

The docs site isn't published while the repository is private. Read it locally:

```bash
pip install mkdocs-material
mkdocs serve                # opens http://127.0.0.1:8000
```

## Problems

- **`pip install -e .` says no `pyproject.toml` found**. You're not in the
  repository folder. `cd` into `PadlockSmith` first.
- **`Python version >=3.11 required`**. Activate the conda environment.
- **Genes listed as "RETRYABLE"**. NCBI/Ensembl rate-limited you or the
  network dropped. Those genes are *not* confirmed absent; run again.
- Anything else: open an issue on GitHub with the error message.
