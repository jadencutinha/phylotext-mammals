# lineage-or-charisma

Does text-embedding similarity between mammal species descriptions recover the evolutionary tree, or does it mainly reflect human attention and charisma? This repo compares a text-distance matrix (from Wikipedia description embeddings) with a phylogenetic-distance matrix (from the Upham et al. 2019 mammal tree) using Mantel and partial Mantel tests.

**Current state: Week 8, results locked 2026-11-11 (analysis B run 2026-11-19, after the lock; analysis C run 2026-11-30, provisional: unverified sign text). The analysis is pre-registered in [`docs/preregistration.md`](docs/preregistration.md), its H2 amendment [`docs/preregistration_amendment_h2.md`](docs/preregistration_amendment_h2.md), the full-scale amendment [`docs/preregistration_amendment_fullscale.md`](docs/preregistration_amendment_fullscale.md) and the secondary-analyses amendment [`docs/preregistration_amendment_secondary.md`](docs/preregistration_amendment_secondary.md). Every result except those of the Amendment 5 extensions, which are in [`reports/tables/extensions/`](reports/tables/extensions/), is listed in [`reports/final_results_index.md`](reports/final_results_index.md). H1 and H2 have been run on the Carnivora pilot ([`reports/week4_report.md`](reports/week4_report.md), [`reports/week5_report.md`](reports/week5_report.md)) and on all mammals ([`reports/week6_report.md`](reports/week6_report.md)).** In the pilot the text–phylogeny correlation is small (r = 0.033 on 284 species) and not significant after controlling for ecology and article length (partial r = 0.020, p = 0.13). At full scale (4,611 species) the primary correlation is slightly negative (r = −0.028), so H1 is not supported and H2 rule (a) fails. Within bats, primates and artiodactyls it is clearly positive, and with common-name head nouns left unmasked it is r = 0.19. In both sets, popular species pairs are described more alike and the tree signal is stronger among obscure species.

The pilot is the default configuration (order Carnivora). Every script also takes `--clade mammalia` (or `make ... CLADE=mammalia`), which deep-merges `clades.mammalia` in `config.yaml` over the defaults and writes to `mammalia/` subdirectories of `data/interim`, `data/processed` and `reports/tables`.

## Results at a glance

- **Every result**, with its role (primary, secondary, robustness, exploratory, post-hoc), specification, statistic, p-value or interval, decision-rule outcome and source table: [`reports/final_results_index.md`](reports/final_results_index.md).
- **Number check**: every headline number quoted in the reports, the README and the amendments, re-derived from the saved tables: [`reports/number_check.md`](reports/number_check.md). It found one erratum, a diagnostic (0.442 should read 0.441), which affects no test. The Week 6 report was corrected on 2026-11-19 with a dated note; Amendment 4 keeps its committed text.
- **Final figures** (300 dpi PNG and PDF) and draft captions: [`reports/figures/final/`](reports/figures/final/), [`captions.md`](reports/figures/final/captions.md).

| | pilot (284 Carnivora) | full scale (4,611 mammals) |
|---|---|---|
| H1, Mantel r (primary spec, MCC tree) | 0.033, p = 0.0285: **supported** | −0.028, p = 1.0: **not supported** |
| H2, partial r given ecology + length | 0.020, p = 0.127: rules (a) and (b) not met | −0.034, p = 1.0: rule (a) not met, rule (b) undefined |
| within orders (descriptive) | | positive in Artiodactyla 0.283, Chiroptera 0.214, Lagomorpha 0.143, Primates 0.139; near 0 in Rodentia and Eulipotyphla |
| post-hoc D, length-matched | | r_LM = +0.017, two-sided p = 0.025 |
| secondary A, ADW − Wikipedia (246 species) | Δ H1 = +0.056 [+0.019, +0.095] | |
| secondary B (LLM charisma) | run 2026-11-19, after the lock. B1 criterion not met: partial r = −0.268, one-sided p = 1.0000. B2: partial r = 0.029, p = 0.0472. Secondary; does not change H1 or H2 | |
| secondary C (zoo signage) | run 2026-11-30; provisional and descriptive only, based on author-reported, unverified sign text (no photos or original notes; verbatim accuracy not established); see `reports/limitations_inventory.md`, item 26 | |

Supporting material for the write-up: [`reports/final_facts.md`](reports/final_facts.md) (verified facts by paper section, with the pre-registration history), [`reports/methods_parameters.md`](reports/methods_parameters.md), [`reports/limitations_inventory.md`](reports/limitations_inventory.md) and [`reports/slide_outline.md`](reports/slide_outline.md).

## Setup

```bash
make setup-locked   # the exact environment that produced the results: Python 3.12.10 and requirements.lock
make setup          # or: a fresh .venv with the package's loose dependency ranges + pytest
make test           # runs the unit tests (no network needed)
make all            # reproduces every result: pilot, full scale, post-hoc D and secondary A, then the final lock and figures
make all OFFLINE=1  # the same, answering every Wikipedia, Wikidata, pageview and ADW request from the caches (fails on a miss)
make week2          # stages 1-5 only (data foundation)
make week3          # stages 5b-8 only (corpus, embeddings, matrices, sanity report)
make week4          # stages 9-13 only (H1 Mantel tests, ecology, attention, diagnostics, report)
make week5          # stages 15-17 (H2 partial Mantel and MRM, exploratory analyses, report); needs make posterior first
make all FORCE=1    # rebuilds every stage, including the downloads and API pulls
```

The results were produced with Python 3.12.10 on macOS arm64 (Apple M3 Pro); `requirements.lock` pins every package version (`pip freeze` of that environment, including the dev and annotation extras). `pyproject.toml` keeps loose ranges and requires Python 3.11+. Dependencies: requests, dendropy, rapidfuzz, pandas, pyyaml, numpy, pyarrow, sentence-transformers (which brings PyTorch), matplotlib, scipy (plus pytest and scikit-bio for dev; scikit-bio is used only to cross-check the Mantel test).

The first `make embed` downloads the two embedding models from the Hugging Face hub (about 1.3 GB and 0.4 GB) and the first `make corpus` downloads one tokenizer file. Both are free and need no account. Everything after that runs offline from the caches.

## Run order and what each step needs

`make all` runs these in order. Each stage skips work whose output is cached, so a rerun from a populated `data/` directory reads the caches. The frozen full-scale species list is never overwritten: stages 19 and 07 stop if it would change.

| order | make target | scripts | needs network | needs | time (measured) |
|---|---|---|---|---|---|
| 1 | `pilot` (`week2` to `week5`, `posterior-h1`) | 01–17 on Carnivora | first run only: MDD, tree, Wikipedia, Wikidata, pageviews, figshare traits, Hugging Face models; `OFFLINE=1` afterwards | `make posterior` (1.2 GB posterior archive, downloaded once) | the 100 pruned posterior trees take about 8 min to build and are then cached; whole stage not timed end to end |
| 2 | `fullscale` | 01–07, 03b, 19, 10, 11, 20–25 with `--clade mammalia` | as above, first run only | the posterior archive; about 3 GB of disk for matrices | pooled H1/H2/MRM passes about 38 min projected on an 8-thread M3 Pro CPU, plus per-order, posterior and exploratory tests (`reports/week6_performance.md`); not timed end to end |
| 3 | `secondary` | 26 (post-hoc D), 29 (ADW), 30 (register comparison) | ADW on the first run only: one request per 8 s, about 3 h; `OFFLINE=1` afterwards | | not timed |
| 4 | `final` | 33 (results index), 34 (number check), 35 (final figures) | no | | about 10 s |
| not in `all` | `charisma` | 31 (`--run 1`, then `--run 2`), 32 | Anthropic API | `ANTHROPIC_API_KEY`; the 50 hand labels committed; `pip install -e .[annotation]` (in `requirements.lock`); about US$1.60 | about 20 min estimated; responses cached |
| not in `all` | `zoo` | 28 | no | `data/raw/zoo_signage/signage.csv` (field checklist: `data/raw/zoo_signage/field_checklist.md`) | run 2026-11-30 (provisional) |
| not in `all` | `extensions` | 36 (commercial embeddings), 37 (TF-IDF), 38 (section groups) | OpenAI API (36 only) | Amendment 5 committed; `OPENAI_API_KEY`; `pip install -e .[extensions]`; about US$0.20 (`make api-estimate` prints the estimate and sends nothing) | all three run 2026-11-19 at both scales (36 with OpenAI only) |

No step needs Adroit. `scripts/slurm/embed_adroit.sh` is an optional cluster route for the full-scale embeddings, which ran on the laptop's GPU in 84–206 s per specification. After the charisma or zoo step, rerun `make final` to fill their rows and draw figure 10.

## Pipeline

| Stage | Command | Reads | Writes |
|---|---|---|---|
| 1 | `make mdd` → `scripts/01_fetch_mdd.py` | MDD zip from the MDD GitHub site | `data/raw/mdd/` (full release), `data/raw/mdd_species_<clade>.csv`, `data/raw/mdd_synonyms_<clade>.csv` |
| 2 | `make tree` → `scripts/02_fetch_tree.py` | Upham 2019 MCC tree | `data/raw/tree/*.tre`, `data/interim/tree_tips_all.csv`, `data/interim/tree_tips_<clade>.csv` |
| 3 | `make reconcile` → `scripts/03_reconcile_names.py` | stage 1 + 2 outputs, Wikipedia + Wikidata APIs | `data/interim/matched.csv`, `residual_review.csv`, `excluded_species.csv`, `unused_tree_tips.csv` |
| 4 | `make prune` → `scripts/04_prune_tree.py` | `matched.csv`, tree | `data/interim/tree_pruned.nwk`, `tree_pruned_mdd_names.nwk`, `cophenetic_distance.csv`, `sanity_check.txt` |
| 5 | `make wiki` → `scripts/05_fetch_wikipedia.py` | `matched.csv`, Wikipedia API | `data/interim/wiki/raw/*.json`, `data/interim/wiki/clean/*.txt`, `data/interim/wiki_texts.csv` |
| 5b | `make corpus` → `scripts/05b_build_corpus.py` | `matched.csv`, `wiki/clean/*.txt`, MDD species and synonym tables | `data/processed/corpus.parquet`, `data/interim/stub_species.csv`, `data/interim/mask_terms.csv` |
| 6 | `make embed` → `scripts/06_embed.py` | `corpus.parquet`, embedding models | `data/processed/embeddings/{model_slug}__{rule}__{mask_level}.npy`, `.species.txt`, `.meta.json` |
| 7 | `make matrices` → `scripts/07_build_matrices.py` | embeddings, `tree_pruned_mdd_names.nwk`, `corpus.parquet` | `data/processed/matrices/species_order.txt`, `phylo.npy`, `text__{model_slug}__{rule}__{mask_level}.npy` |
| 8 | `make sanity` → `scripts/08_sanity_report.py` | matrices, `corpus.parquet`, `matched.csv` | `reports/week3_sanity.md`, `reports/figures/*.png` |
| 9 | `make h1` → `scripts/09_run_h1.py` | text and phylogenetic matrices | `reports/tables/h1_mantel.csv`, `h1_mantel_families.csv`, `reports/figures/week4/h1_*.png` |
| 10 | `make ecology` → `scripts/10_build_ecology.py` | EltonTraits 1.0 and COMBINE from figshare, MDD species and synonym tables | `data/raw/traits/`, `data/interim/traits_name_map.csv`, `traits_residual_review.csv`, `data/processed/traits.csv`, `matrices/ecology.npy`, `ecology_unweighted.npy`, `ecology_species.txt`, `reports/tables/ecology_missing.csv`, `docs/ecology_traits.md` |
| 11 | `make attention` → `scripts/11_build_attention.py` | `matched.csv`, `corpus.parquet`, Wikipedia API, Wikimedia Pageviews API | `data/processed/attention.csv`, `pageviews_monthly.csv`, `matrices/attention_pageviews.npy`, `attention_length.npy`, `attention_combined.npy`, `attention_mean_log_pageviews.npy` |
| 12 | `make diagnostics` → `scripts/12_confound_diagnostics.py` | phylogenetic, ecology, attention and primary text matrices | `reports/tables/confound_mantel.csv` |
| 13 | `make report` → `scripts/13_week4_report.py` | the tables above, `reports/week4_notes.md` | `reports/week4_report.md` |
| 14 | `make posterior-h1` → `scripts/14_posterior_h1.py` (optional, see below) | posterior archive, primary text matrix | `reports/tables/h1_posterior.csv`, `reports/figures/week4/h1_posterior.png` |
| 15 | `make h2` → `scripts/15_run_h2.py` | text, phylogenetic, ecology and attention matrices, posterior archive | `reports/tables/h2_partial_mantel.csv`, `h2_mrm.csv`, `h2_posterior.csv`, `reports/figures/week5/h2_*.png` |
| 16 | `make exploratory` → `scripts/16_exploratory.py` | primary text matrix, phylogenetic and control matrices | `reports/tables/exploratory_well_known.csv`, `exploratory_nonlinear.csv`, `reports/figures/week5/exploratory_*.png` |
| 17 | `make report5` → `scripts/17_week5_report.py` | the Week 5 tables, `reports/week5_notes.md` | `reports/week5_report.md` |
| 18 | `scripts/18_scaling_benchmark.py` (run by hand) | none (random matrices at full-mammal size), the embedding models | `reports/tables/scaling_benchmark.csv` |
| 3b | `scripts/03b_residual_rules.py --clade mammalia` | full-scale `matched.csv` | moves non-exact, non-synonym tree matches and synonym-only Wikipedia titles to `residual_review.csv` (amendment 3, Change 1) |
| 19 | `scripts/19_freeze_species.py --clade mammalia` (`--candidate` to preview) | full-scale corpus, matches | `data/processed/mammalia/matrices/species_order.txt` (frozen), `species_by_order.csv`, `stubs_by_order.csv`, `reports/figures/week6/stubs_by_order.png` |
| 20 | `scripts/20_coverage_by_order.py --clade mammalia` | traits, attention, frozen order | `coverage_by_order.csv`, `trait_missing_rate_by_order.csv` |
| 21 | `scripts/21_replication.py` | pilot and full-scale outputs | `replication.csv`, `replication_mask_terms.csv`, `replication_notes.json` (amendment 3, section 6) |
| 22 | `scripts/22_fullscale_tests.py` (`--benchmark` first) | full-scale matrices | `h1_mantel.csv`, `h2_partial_mantel.csv`, `h2_mrm.csv`, `per_order.csv`; `reports/week6_performance.md` |
| 23 | `scripts/23_posterior_fullscale.py` (`--trees-only` to cache) | posterior archive, full-scale matrices | `data/interim/mammalia/posterior/*.npy`, `posterior.csv`, `posterior_summary.csv` |
| 24 | `scripts/24_exploratory_fullscale.py` | full-scale matrices | `exploratory_pageview_quartiles.csv`, `exploratory_nonlinear.csv` |
| 25 | `scripts/25_week6_figures.py` | the Week 6 tables | `reports/figures/week6/*.png` |

Every script takes `--force` and `--config PATH`. Stages 3, 5 and 11 also take `--offline`, which answers every API request from the cache and fails if a response is missing. Every CSV written gets a `.meta.json` sidecar with its sha256, row count, creation time, and source (for example, the MDD version).

Optional: `make posterior` downloads the full 10,000-tree posterior from VertLife (`Completed_5911sp_topoCons_NDexp.zip`, about 1.2 GB) as 10,000 single-tree Newick files. Posterior tips are labelled `Genus_species`, the MCC tree's labels without the `_FAMILY_ORDER` suffix, and the two sets match one to one, so the Week 2 reconciliation applies to every tree. `make posterior-h1` (`scripts/14_posterior_h1.py`, about 8 minutes) repeats the primary H1 test on the 100 trees fixed by amendment A1.3 of the pre-registration and writes `reports/tables/h1_posterior.csv` and `reports/figures/week4/h1_posterior.png`; `make report` includes the result when that table exists. It is not part of `make week4` because of the download. The 100 pruned distance matrices are cached in `data/interim/posterior_phylo.npz` (about 8 minutes to build, then reused by stages 14 and 15).

### Data sources (MDD and tree checked 2026-09-24; trait files checked 2026-10-04)

- **MDD v2.5** (released 2026-07-28): `https://raw.githubusercontent.com/mammaldiversity/mammaldiversity.github.io/master/assets/data/MDD.zip`. Stage 1 picks the highest-versioned `MDD_v*_*species.csv` and `Species_Syn_Current_v*.csv` inside the zip, so a new MDD release is picked up without code changes.
- **Upham et al. 2019 tree**: the MCC tree of the *completed, topology-constrained, node-dated (NDexp)* posterior, from the authors' repo `n8upham/MamPhy_v1` (`MamPhy_fullPosterior_BDvr_Completed_5911sp_topoCons_NDexp_MCC_v2_target.tre`). The matching 10k posterior is on `data.vertlife.org/mammaltree/`.
- **EltonTraits 1.0** (Wilman et al. 2014): `MamFuncDat.txt` from figshare, `https://ndownloader.figshare.com/files/5631084` (doi:10.6084/m9.figshare.3559887). The original `esapubs.org` copy is also still online.
- **COMBINE** (Soria et al. 2021): `trait_data_reported.csv` from figshare, `https://ndownloader.figshare.com/files/27703263` (doi:10.6084/m9.figshare.13028255, version 4).

## Week 3: corpus, embeddings, and distance matrices

The species ID everywhere is the MDD binomial (`Panthera leo`), the `species` column of `matched.csv`. Tree tips use the same name with an underscore.

### Corpus (stage 5b)

`corpus.parquet` has one row per matched species with the columns `species_id`, `family`, `text`, `n_tokens`, `is_stub`, plus `text_<level>` and `n_masked_<level>` for each masked level. `text`, `n_tokens` and `is_stub` always describe the unmasked text, so the stub set is the same at every mask level. `n_tokens` is counted with the tokenizer named in `corpus.tokenizer`, without special tokens. A species whose text is shorter than `corpus.min_tokens` (50) gets `is_stub = True` and a row in `stub_species.csv`.

Stubs are flagged and still embedded. `matrices.exclude_stubs: true` (the current setting) leaves them out of every matrix and of `species_order.txt`. For a sensitivity check, `make matrices-sensitivity` (`scripts/07_build_matrices.py --sensitivity`) drops every species under `matrices.sensitivity_min_tokens` (100) and writes a complete, separately ordered set of matrices to `data/processed/matrices_min100/`. It reuses the cached embeddings and does not touch the primary matrices.

### Name masking (stage 5b)

`masking.levels` in `config.yaml` lists the mask levels to build; the first is the primary one (currently `strict`). Every level is embedded and gets its own matrices.

- **`none`**: the cleaned text as fetched.
- **`taxonomy`**: scientific names are replaced by `masking.token` (`[TAXON]`). The vocabulary is built from the MDD tables for the whole target clade, not just the species being described:
  - order, suborder, family, subfamily and genus names, matched case-insensitively with plurals, wherever they occur;
  - terms derived from family-group names (`Felidae` → `felid`, `feline`; `Lutrinae` → `lutrine`; `Caniformia` → `caniform`), plus `masking.extra_taxonomy_terms` for names MDD's columns do not supply (`pinniped`, `carnivoran`, tribes and superfamilies);
  - current species epithets wherever they occur;
  - a genus followed by one or two epithets as a single mask, where the epithets may be any current or MDD synonym name, and abbreviated forms such as `P. leo` and `P. l. persica`;
  - genus names from MDD synonyms (`Felis` for the lion's original combination);
  - any word containing a genus name of six or more letters (`Propoecilogale`).
- **`strict`**: taxonomy masking plus the head noun of every MDD common name (main and other common names), with plurals: `cat`, `bear`, `fox`, `wolf`, `otter`, `mongoose`, `seal`, and so on.

Rules that keep ordinary English out of the mask:

- Synonym epithets are masked only inside a scientific name, because many are English words (`major`, `minor`, `vision`).
- A historical genus spelled like a current common name (`Hyena`, `Coati`, `Serval`) is left to the strict level. Current genera and epithets that double as common names (`lynx`, `caracal`, `puma`, `serval`, `binturong`) are masked at the taxonomy level.
- `masking.keep_terms` are never masked (`canines`), and `masking.keep_when_followed_by` spares a term before listed words (`canine teeth` stays, `a canine native to` is masked).

Adjacent masks collapse into one, so a binomial becomes a single `[TAXON]`. Names of taxa outside the clade (prey species, for example) are not masked. `mask_terms.csv` lists every replaced surface form with its count, per level, for auditing. The corpus build fails if any masked text still contains its own genus name, and a test checks the same on the built corpus.

### Embeddings (stage 6)

`embedding.models`, `embedding.rules` and `masking.levels` in `config.yaml` are lists, and stage 6 embeds the corpus once per model, rule and mask level. Adding a model is one more line under `models`. The first entry of each list is the primary one used for the main tables in the sanity report.

Two long-text rules are applied identically to every species:

- **`chunk`**: the text is tokenized with the model's own tokenizer and split into passages that fit the model's maximum sequence length (512 tokens for `bge-large-en-v1.5`, 384 for `all-mpnet-base-v2`, both including the two special tokens). Consecutive passages share `embedding.chunk_overlap` tokens. Passages are sized evenly, so a text just over the limit becomes two similar halves, not one full passage and a few leftover tokens. Each passage is embedded, the passage embeddings are averaged, and the average is L2-normalized.
- **`truncate`**: only the first passage-worth of tokens is embedded, then L2-normalized.

`embedding.max_tokens` lowers the per-passage limit for every model; `null` uses each model's own limit. Passages are passed to the model as token ids, so no passage can be silently truncated by the library. The device is picked automatically (`cuda`, then `mps`, then `cpu`) unless `embedding.device` names one.

Each output is cached as `{model_slug}__{rule}__{mask_level}.npy` (float32, one row per species, stubs included) with a matching `.species.txt` giving the row order and a `.meta.json` recording the model, rule, mask level, limits, per-species token and passage counts, and the corpus hash. A cached file is reused unless `--force` is given or its recorded settings no longer match the config or corpus. `--model`, `--rule` and `--mask` restrict a run to one combination.

### Distance matrices (stage 7)

- **Text distance**: 1 − cosine similarity between the normalized embeddings.
- **Phylogenetic distance**: patristic distance from the pruned tree with dendropy, in millions of years of branch length. On this ultrametric tree that is twice the divergence time of the two species.

`species_order.txt` is the single canonical order (species IDs sorted alphabetically, one per line). Every matrix is reindexed to it before saving. `distances.save_matrix` refuses a matrix that is not square, symmetric, zero on the diagonal, finite, and non-negative, and it records a hash of the species order in the matrix's `.meta.json`. `distances.load_matrix` raises `SpeciesOrderError` if a matrix's shape or recorded hash does not match `species_order.txt`, so a stale or misaligned matrix cannot be loaded quietly. Load matrices through `load_matrix`, not `np.load`.

### Sanity report (stage 8)

`reports/week3_sanity.md` covers corpus statistics and the stub list, what each mask level removes, nearest neighbours in text and phylogenetic space for the species in `week3_sanity.showcase_species`, within-family against between-family text distance, a comparison of the three mask levels on that family check, heatmaps in tree tip order, text distance against phylogenetic distance, and description length against near-neighbour count. The nearest-neighbour and family checks are repeated for every model and rule. The report is descriptive only.

The report is regenerated on every run. Hand-written observations live in `reports/week3_notes.md`, which the script appends to the report unchanged; edit that file, not the report.

## Week 4: pre-registration, H1, and the H2 control matrices

`docs/preregistration.md` fixes the primary specification (bge-large / chunk / strict, Spearman), H1, the permutation count and seed, the robustness variants and the H2 control matrices. It was committed before any Mantel test was run. Changes go in its dated "Amendments" section. The settings it fixes are in `config.yaml` under `stats` and as the first entries of `embedding.models`, `embedding.rules` and `masking.levels`; do not change them without an amendment.

### Mantel test (`src/lineage_charisma/stats.py`)

`mantel(x, y, method, permutations, seed, alternative)` correlates the upper triangles of two distance matrices and builds the null distribution by reordering the rows and columns of `y` together. It returns r, the p-value, the null distribution and the number of pairs. p = (1 + permuted statistics at least as extreme as the observed one) / (1 + permutations). Spearman ranks the distances once, with average ranks for ties. The permutation loop is vectorized: 9,999 permutations of a 284 × 284 matrix take about 4 seconds. Every call starts a fresh generator from the seed, so a result does not depend on which tests ran before it. The tests check the statistic against scipy, the null against an explicit permutation loop, and r and p against scikit-bio's `mantel`.

The same module has `partial_mantel(x, y, controls, ...)` and `mrm(response, predictors, ...)`, used in Week 5 (see below).

### H1 (stage 9)

`h1_mantel.csv` has one row per model, rule, mask level and method (`model, rule, mask, method, r, p, n_pairs, is_primary`), 24 rows in all. `is_primary` marks the one row that decides H1. `h1_mantel_families.csv` repeats the primary specification inside the three largest families, as description only. Week 4 figures go in `reports/figures/week4/`. Stage 8 clears only its own figures (the five filename prefixes it writes) before a rebuild.

### Ecological distance (stage 10)

Stage 10 downloads EltonTraits 1.0 (`MamFuncDat.txt`) and COMBINE (`trait_data_reported.csv`, the reported values, not the imputed ones) from figshare and checks each file's md5 against `config.yaml`. Trait-database names are matched to MDD species with the Week 2 engine, treating each database's names as the "tips". Every match and its rule is in `traits_name_map.csv`; species with no record in a database are in `traits_residual_review.csv`. **If more than `traits.max_unmatched` (5) unmatched species have not been reviewed the stage stops** so the list can be looked at. Reviewed species are listed in `traits.reviewed_missing` in `config.yaml` (currently nine: eight absent from EltonTraits, which follows the older MSW3 taxonomy, and the domestic cat, absent from COMBINE); `make ecology ACCEPT_RESIDUAL=1` goes on without listing them.

The traits are the pre-registered list in `traits.TRAITS`: ten diet percentages, foraging stratum and three activity flags from EltonTraits, and habitat breadth, three terrestrial or aquatic flags and log10 body mass from COMBINE. `docs/ecology_traits.md` is written by the stage and lists every trait with its type, weight and missing-data rate. Distance is Gower distance with the pairwise-available rule (a pair's distance is the weighted mean over the traits both species have; nothing is imputed). `ecology.npy` weights the six trait groups equally and is the primary matrix; `ecology_unweighted.npy` weights every column equally and is a robustness variant. Both follow `ecology_species.txt`, which is `species_order.txt` less any species that has no ecological distance to some other species. Load them with `load_matrix(path, ecology_species.txt)`.

### Attention distance (stage 11)

Stage 11 pulls monthly English Wikipedia pageviews for 2023-01 through 2025-12 (`attention` in `config.yaml`: all access methods, agent = user). The Pageviews API records views under the title a reader asked for, so the stage resolves each article's current title and sums over the article and every main-namespace redirect to it; views from before a rename are then counted. Requests carry the project User-Agent, are rate-limited, retried with backoff, and cached under `data/interim/api_cache/pageviews/`. A title with no views in the window (HTTP 404) counts as zero.

`attention.csv` has, per species, the median monthly pageviews, `log_pageviews` = log(1 + median) and `log_length` = log(`n_tokens`). The matrices are `attention_pageviews.npy` and `attention_length.npy` (absolute difference of each variable), `attention_combined.npy` (Euclidean distance on the two variables standardized to mean 0 and standard deviation 1), and `attention_mean_log_pageviews.npy` (the pair's mean log pageviews, for the later "both well-known" check). The last one is not a distance and has a non-zero diagonal.

### Diagnostics and report (stages 12 and 13)

Stage 12 runs Spearman Mantel tests (two-sided) between phylogeny, the two ecology matrices and the three attention matrices, and between the primary text matrix and each control. These are marginal correlations; nothing is partialled. Stage 13 writes `reports/week4_report.md` from the tables and appends `reports/week4_notes.md` unchanged; edit the notes, not the report.

## Week 5: H2, partial Mantel tests and MRM

The H2 plan is [`docs/preregistration_amendment_h2.md`](docs/preregistration_amendment_h2.md), committed (and pushed) before any partial Mantel test or MRM was run on the project's data. It fixes the species set, the primary model, the two decision rules, the robustness variants and the exploratory analyses.

### Partial Mantel and MRM (`src/lineage_charisma/stats.py`)

- `partial_mantel(x, y, controls, ...)`: the correlation between the residuals of `x` and `y` after each is regressed on the control matrices (upper triangles, ranked first for Spearman). The null distribution reorders the rows and columns of `x` together and recomputes the partial correlation, so the focal predictor goes in as `x` (phylogeny) and the response as `y` (text).
- `mrm(response, predictors, ...)`: least-squares regression of the response's upper triangle on the predictors' (Lichstein 2007). It returns standardized coefficients, coefficients and intercept on the scale analysed, R², and permutation p-values (two-sided on each coefficient's pseudo-t, from reordering the response matrix).
- `mantel_on_pairs(x, y, pairs, ...)`: a correlation over a subset of species pairs, with the set of pairs held fixed under permutation. Used only by the exploratory quartile analysis.

Both tests reuse the Week 4 permutation code, since a permuted partial correlation or regression needs only the permuted correlations between matrices. Tests check the partial correlation against residuals from an explicit least-squares fit and against the textbook one-control formula, MRM coefficients and R² against ordinary least squares, and both null distributions against explicit permutation loops. scikit-bio has no partial Mantel test or MRM, so the outside cross-check is the one-predictor case, where MRM reduces to the plain Mantel test (which is checked against scikit-bio). The synthetic cases in the plan are covered: text built from phylogeny plus noise keeps its partial r given an unrelated control, text built only from a control correlated with phylogeny gives a partial r near zero, and results are reproducible from the seed.

### H2 (stage 15)

`src/lineage_charisma/h2.py` loads phylogeny and the control matrices cut to the 283 species with ecology data and holds the models named in the amendment. `h2_partial_mantel.csv` has one row per analysis and model: `analysis` (`primary`, `secondary`, `variant`, `unweighted_gower`, `complete_traits`), `model_id`, the text matrix, the controls, `raw_r` and `raw_p` on the same species, `partial_r`, `partial_p`, `share_of_raw`, `change` (raw minus partial), the two decision rules (`survives`, `confounded`) and `is_primary`. `h2_mrm.csv` has one row per predictor per fit. `h2_posterior.csv` has the raw and primary partial r for each of the 100 posterior trees. `make h2 H2_ARGS=--skip-posterior` leaves the posterior trees out.

### Exploratory analyses (stage 16)

Two analyses planned in section 9 of the amendment and labelled exploratory everywhere: species pairs split into quartiles of mean log pageviews, and H1 and the primary H2 model rerun with phylogenetic distance log-transformed (Pearson only, since a log transform cannot change a Spearman correlation) or capped at 30 My.

### Report (stage 17)

Stage 17 writes `reports/week5_report.md` from the tables and appends `reports/week5_notes.md` unchanged; edit the notes, not the report. The notes hold the interpretation and the go/no-go for scaling to all mammals, which rests on the timings in `reports/tables/scaling_benchmark.csv` (`scripts/18_scaling_benchmark.py`, run by hand; it times the Mantel code on random matrices of 5,911 species and the embedding models on this machine).

## Week 6: the full-scale analysis (all mammals)

Run with `--clade mammalia`. The order is: stages 1–3, `03b_residual_rules.py`, 4, 5, 5b, `19_freeze_species.py --candidate` (review), then `19_freeze_species.py` (commit the list before anything else), 6, 7, 10 (`--accept-residual`), 11, 20, `22_fullscale_tests.py --benchmark`, 21 (replication, before any full-scale result is read), 22, 23, 24, 25. Stage 7 refuses to change the frozen order at full scale. The full-scale overlay restricts the embeddings to the four registered specifications (`clades.mammalia.embedding.combos`) and uses the full-scale masking rules (Change 2).

### Permutation tests at full scale (`src/lineage_charisma/condensed.py`)

The full-scale code works on condensed upper-triangle vectors. Each matrix is ranked once; each permutation gathers the permuted vector through an int32 index array and multiplies it by every fixed vector in one float32 product, on a thread pool. Permutations are drawn in chunks from one generator, so results do not depend on chunk size or thread count. Tests that permute the same matrix on the same species share one pass, and 999-permutation tests reuse the first 999 permutations of a 9,999-permutation pass. `tests/test_condensed.py` checks all of this against the square-matrix code in `stats.py`, which remains the reference. Patristic distances (`phylo.cophenetic_matrix`) are a vectorized form of dendropy's calculation and are bit-identical to it.

### Optional cluster run

`scripts/slurm/embed_adroit.sh` runs stage 6 on a Princeton Adroit GPU node. The Week 6 run did not need it: embeddings took under 4 minutes per specification on the local Apple GPU.

## Week 7: secondary analyses (amendment 4)

| stage | script | output |
|---|---|---|
| 26 | `scripts/26_length_matched.py` (post-hoc, section D) | `reports/tables/mammalia/posthoc_length_matched*.csv` |
| 27 | `scripts/27_annotation_sheet.py` | `data/interim/annotation_validation.csv`, `annotation_instructions.md`, `annotation_validation_key.csv` |
| 28 | `scripts/28_zoo_signage.py [--input CSV]` | `reports/tables/secondary/zoo_*.csv`; needs `data/raw/zoo_signage/signage.csv` in the format of `template.csv` |
| 29 | `scripts/29_fetch_adw.py` (one request per 8 s; about 3 hours uncached) | `data/raw/adw/pages/`, `data/interim/adw/adw_texts.csv` (not committed), `reports/tables/secondary/adw_coverage*.csv` |
| 30 | `scripts/30_register_comparison.py` | `register_comparison.csv`, `register_bootstrap.csv`, `reports/figures/week7/register_comparison.png` |
| 31 | `scripts/31_annotate.py --run 1`, then `--run 2` | `data/interim/annotation/`; refuses to call the model until the hand labels are committed; needs `ANTHROPIC_API_KEY` and `pip install -e .[annotation]` |
| 32 | `scripts/32_charisma_analysis.py` | `charisma_agreement.csv`, `charisma_tests.csv`, `charisma_mrm.csv`, `data/processed/matrices/charisma_content.npy` |
| 33 | `scripts/33_results_index.py` | `reports/final_results_index.md` (rerun after any result changes) |

`scripts/27_annotation_sheet.py` is a one-time step that has already been run. It never overwrites a sheet that exists, so it is not part of `make all`.

## Week 8: lock, verification and final figures

| stage | script | output |
|---|---|---|
| 33 | `scripts/33_results_index.py` | `reports/final_results_index.md` |
| 34 | `scripts/34_verify_numbers.py` | `reports/number_check.md`. It re-derives every headline number quoted in the reports, README and amendments from the saved tables, recomputes the Week 6 same-order diagnostics from the full-scale matrices, lists any untraced numbers, and exits non-zero on any mismatch that is not a recorded erratum. |
| 35 | `scripts/35_final_figures.py` | `reports/figures/final/fig01`–`fig09` (`fig10` once analysis B has run) as 300 dpi PNG and PDF, plus `reports/tables/final_masking_effect.csv` |

`make final` runs all three. The figures share one style, set in `src/lineage_charisma/plotstyle.py` (`save_final`):
- Helvetica Neue, 9 pt, 7.2 in wide;
- blue for the pilot, orange for the full scale, grey for reference values;
- filled markers for p < 0.05 and hollow markers for p ≥ 0.05, so no reading depends on colour alone.

The palette was checked under simulated colour-vision deficiency. The figure plan written in Week 7 is in `reports/week8_figure_plan.md`.

### Extension analyses (Amendment 5, designed after the lock)

[`docs/preregistration_amendment_extensions.md`](docs/preregistration_amendment_extensions.md) adds three secondary analyses, designed after the main results were locked. None of them can change an H1 or H2 conclusion.

All three ran on 2026-11-19 at both scales: A (OpenAI only), B (TF-IDF) and C (section groups). Dates are US Eastern; the table metadata is in UTC and reads 2026-11-20. The results are in `reports/tables/extensions/` (pilot) and `reports/tables/extensions/mammalia/` (full scale); they are not in `reports/final_results_index.md`. These letters are Amendment 5's own, separate from Amendment 4's secondary analyses A–C.

| stage | script | analysis |
|---|---|---|
| 36 | `scripts/36_api_embeddings.py` | A: primary H1 and H2 at both scales with OpenAI `text-embedding-3-large` (Voyage was dropped before any request; Amendment 5, Change 1). With no flag it prints the cost estimate only; `--embed` sends the requests (cached); `--test` runs the tests from the cache. |
| 37 | `scripts/37_tfidf_baseline.py` | B: the same tests on TF-IDF vectors of the strict-masked texts. |
| 38 | `scripts/38_section_groups.py` | C: H1 per section group (appearance, behavior, distribution/habitat, diet, other), descriptive. `--map-only` writes the heading-to-group table and nothing else. |

Shared code is in `src/lineage_charisma/extensions.py` and the tests are in `tests/test_extensions.py`. Each script stops before computing any statistic, and 36 before sending any request, unless the amendment is committed and unchanged.

## Outputs of stage 3

- **`matched.csv`**: one row per species that has both a tree tip and a validated English Wikipedia article. The key columns are `species | tree_tip | wiki_title | match_method | confidence`. The rest are provenance: `wiki_validation`, `wiki_source`, `wiki_qid`, `matched_on`, `tree_binomial`, `mdd_id`, `family`, `genus`, `common_name`, `extinct`, `domestic`.
- **`residual_review.csv`**: anything the pipeline could not decide with confidence. It is meant to be small, and it is currently empty.
- **`excluded_species.csv`**: MDD species with no counterpart in the 2019 tree. Most are species split or described after 2019 (e.g. *Leopardus garleppi*, *Mustela richardsonii*). The rest are extinct (*Lutra nippon*) or domestic (*Canis familiaris*, *Mustela furo*). Each row records the nearest tip and its fuzzy score as evidence that no counterpart was missed.
- **`unused_tree_tips.csv`**: tree tips not used, each with a reason. `junior_synonym_of_mdd_species` means MDD now lumps that tip into a species that already matched another tip. `no_mdd_counterpart` covers fossil taxa such as *Smilodon populator*.

### How names are reconciled

Names are first normalized: case and whitespace fixed, underscores turned into spaces, subgenus parentheses dropped, `cf./aff./sp.` qualifiers removed, trinomials cut to binomials, and `incertae sedis` rejected. Matching to tree tips then runs in passes. Each pass only sees tips not yet claimed, and a tip claimed by more than one species goes to review instead of being assigned.

1. **exact**: the MDD name equals a tip binomial.
2. **legacy_name**: MDD's own `MSW3_sciName` / `CMW_sciName` crosswalk (e.g. *Urva javanica* → `Herpestes_javanicus`).
3. **synonym**: MDD synonym records. Each record's original combination is used, with subspecies raised to species rank (*Canis aureus algirensis* → *Canis algirensis*, never *Canis aureus*), plus the current genus with each synonym's root name.
4. **epithet_in_family**: the same epithet after normalizing Latin gender endings (*griseus/grisea*, *edwardsi/edwardsii*), within the same family or genus.
5. **fuzzy**: rapidfuzz ratio within the same family. At or above `fuzzy_accept_threshold`, with a clear gap to the runner-up, the match is accepted. Between `fuzzy_review_threshold` and the accept threshold it goes to review. This catches the tree's misspelled `Otaria_bryonia`.
6. **wiki_bridge**: a leftover MDD species and a leftover tree tip of the same family whose names resolve to the same Wikipedia article (*Canis lupaster* ↔ tree tip `Canis_anthus`, both → "African wolf").

Wikipedia titles are found through the MediaWiki API with redirects followed. The candidates tried, in order, are: the scientific name, the tree name, the legacy names, the common names, then the synonyms. A final fallback searches Wikidata for items whose taxon name (P225) matches. Every candidate article is **validated** against its Wikidata item. The grades, best first:

- `exact`: P225 equals the MDD name.
- `subspecies_article`: P225 is a trinomial whose last epithet gives the MDD name.
- `synonym`: P225 is one of the species' known synonyms.
- `genus_transfer`: a species-rank item with the same epithet in another genus.
- `name_redirect`: the scientific name redirects straight to a species-rank article.

The last two grades are only allowed when the query was the scientific, tree, or legacy name. When two species land on the same article, the higher grade keeps it and the other species goes on to its next candidate. This stops newly split species from taking their parent species' article.

Leftover review items are then settled automatically where the evidence decides them. If a review species' candidate tip resolves to a different article than the species itself, the candidate is rejected.

## Wikipedia preprocessing rule (stage 5)

The same rule is applied to every species:

1. Fetch the page's plain text with the TextExtracts API (`explaintext`, `exsectionformat=wiki`). This removes infoboxes, tables, references, and markup on the server side. The revision id and timestamp are stored for reproducibility.
2. Keep the **lead** (text before the first heading) plus the **first section whose heading matches** `wikipedia.description_headings` in config (Description, Physical description, Characteristics, ...), together with its subsections.
3. Clean both parts with `wiki.clean_text`: Unicode NFC, any leftover citation markers (`[1]`, `[citation needed]`), templates, HTML, and wiki-link markup removed, empty parentheses dropped, whitespace normalized.

`wiki_texts.csv` records, for each species, whether a description section was found and which heading it came from. Species without one keep only the lead, and the `has_description` flag makes that visible in later analysis.

## API politeness

There is one requests session with a descriptive User-Agent (`wikipedia.user_agent` in config). Requests are throttled to at most one per `min_interval_seconds`. Titles and Wikidata entities are batched 50 per request, and `maxlag=5` is sent. HTTP 429/5xx responses and `maxlag` errors are retried with exponential backoff, and `Retry-After` is honoured. Every response is cached in `data/interim/api_cache/`, so a live pull happens only once.

Animal Diversity Web (Week 7, register comparison) is fetched at most once every 8 seconds, following its `robots.txt` `Crawl-delay`. It uses the same User-Agent, and every response is cached in `data/raw/adw/`.

## Credits and licences

- **Animal Diversity Web.** Species account text from Animal Diversity Web (Myers, P., R. Espinosa, C. S. Parr, T. Jones, G. S. Hammond and T. A. Dewey, University of Michigan Museum of Zoology, https://animaldiversity.org) is used for the register comparison under the Creative Commons Attribution-NonCommercial-ShareAlike 3.0 licence (https://creativecommons.org/licenses/by-nc-sa/3.0/). The full texts are not redistributed in this repository; only derived statistics and short attributed excerpts are. Material derived from ADW text is shared under the same licence.
- **Wikipedia** text is used under CC BY-SA 4.0; the pageview counts come from the Wikimedia Pageviews API.

## Layout

```
config.yaml                 target clade, paths, sources, thresholds, wiki rule
src/lineage_charisma/
  config.py                 config loading and path resolution
  io_utils.py               caching, atomic writes, provenance sidecars, downloads
  taxonomy.py               MDD loading, name normalization, reconciliation engine
  phylo.py                  tree loading, tip parsing, pruning, cophenetic distances
  wiki.py                   API client, title resolution/validation, text preprocessing
  corpus.py                 corpus table, token counts, stub flagging
  masking.py                name-masking vocabulary from MDD, the masker, leak checks
  embed.py                  chunking, pooling, normalization, model wrapper, embedding cache
  distances.py              text and phylogenetic matrices, species-order alignment, validation
  sanity.py                 nearest neighbours, family and length summaries for the report
  stats.py                  Mantel, partial Mantel and MRM with a shared vectorized permutation null
  traits.py                 EltonTraits and COMBINE loading, name matching, Gower distance
  attention.py              Wikimedia pageviews client, attention variables and matrices
  posterior.py              the pre-registered draw of posterior trees and their cached distance matrices
  h2.py                     the H2 species subset, models and decision rules
  plotstyle.py              one palette and figure style for every report
scripts/01..35_*.py         one script per pipeline stage (03b, 05b included); see the run-order table
tests/                      unit tests (no network or model needed); tests/fixtures holds saved API responses
reports/                    weekN reports, final_results_index.md, number_check.md, final_facts.md, methods_parameters.md,
                            limitations_inventory.md, slide_outline.md, figures/ (final/ for publication), tables/
docs/                       pre-registration and its amendments 2-4, ecology trait notes
requirements.lock           pinned package versions of the environment that produced the results
data/                       gitignored: raw/, interim/, processed/
```
