# Handoff, 2026-12-24

**Author:** Olumuyiwa Oluwasanmi

For whoever takes up the work next. Read [AGENTS.md](../../AGENTS.md) and `config/cpp_details.txt` (the code policy) first;
the list of work is [BACKLOG.md](BACKLOG.md): 69 of 169 rows are done.

## State

| What | Where |
| :--- | :--- |
| Last version with every test passed (1011, Linux) | `bb4ec762`, batches 53 and 54 |
| `main` since then | batches 55 and 56, **merged without a build or a test run of the whole**; their modules passed their own tests one by one |
| Last version tested on Windows and macOS too | `6721aab4`, batch 40 |
| Unfinished work | nine branches `work/open-*` on every remote and on the NAS |

Nothing is running: no build, no test, no agent.

## First steps, in this order

1. **Build and test `main` on Linux** (BL-060). Expect missing imports or a duplicate row rather than wrong results.
2. **`wkb_action` and `wkb_level`** in `wave_mechanics` agree with their references to 5 or 6 digits only for some inputs (BL-061).
3. **`lame_polynomial_second`** fails or hangs at some seeds (BL-062).
4. Then rows of the backlog, one at a time. A row is closed when what stands after "Left:" is written, tested and documented; a new
   idea becomes a new row and does not keep the old one open.

## The open branches

One commit each, on top of the last finished commit of that stream. **Not built, not tested, not for `main` as they are.** They can
hold defects that were planted to see whether a test catches them; `work/open-quick` has one for certain, in `reliability` or
`spatial_statistics`. Read every line of the difference before you take anything.

| Branch | Holds | Row |
| :--- | :--- | :--- |
| `work/open-quick` | `spatial_statistics`, `reliability` | BL-013q |
| `work/open-registry` | `multiwavelets`, just begun | BL-033c |
| `work/open-graphs` | gaps in `product_green`, `round_green`, `tensor_green` | BL-050 |
| `work/open-nist` | `lame_equation`, `lame_other_solutions`, `heun_pairs` | BL-005f |
| `work/open-graphics` | a generator that turns the examples of the pages into tests, and about 300 repaired pages | BL-030c |
| `work/open-hypercomplex` | `laplace_inversion` (numerical); two known answers on the vertical line were still wrong | BL-013k |
| `work/open-gpuptrs` | `thermo_elasticity`, `fluid_structure`, `mechanical_parts`, `electronic_parts`; the fit of `yieldcurve` still ends in a poorer minimum in two cases | BL-026c |
| `work/open-railway` | `grand_canonical`, `virial`; the repair of `wave_mechanics` | BL-025b, BL-061 |
| `work/open-algebra` | a few lines in `elementary_tower`; the general Risch algorithm was not begun | BL-013r |

The plan for the Risch algorithm: (1) Hermite reduction and the residue criterion for one logarithm or one exponential, (2) the Risch
differential equation, (3) the limited integration problem and nested towers, (4) the proof that no elementary integral exists as an
answer of its own, (5) algebraic extensions. Of 357 test integrals 97 are solved, none wrongly; all 30 logarithmic ones are refused.

## What the owner has decided

- **Features first, compatibility later.** A batch lands when Linux passes. Windows and macOS come after the features, but every line
  is written portably now; `scripts/policy_check.py` stops what a pattern can find.
- **Few tokens.** Ask before starting more than one agent and say what it will cost. One agent on one row; let scripts wait, not the model.
- **Little load.** On the build server at most 4 of its 18 cores, only its hard disk (`/scratch`), never its SSD, and of its GPUs only the RTX 5090.
  Nothing heavy on the owner's PC. There, `python` and never `python3`, which opens a download window; builds and tests start
  through `scripts/quiet_run.ps1`, so that no error box appears.
- **Precision first.** More bits before a refusal; a refusal only at a stated limit of work; no doubtful digits.
- **No repetition.** Ask `python scripts/catalog.py find "<what it does>"` before writing a function. Exact and unlimited is the plain name, 64 bits is `_int64`.
- **Loose coupling.** An interface imports only modules whose types it names; no logic in interfaces.
- **Commit, push to every remote and sync to the NAS often**, and check the copy instead of believing the script. A repair of a wrong result lands alone and at once.
- Commits have one author, the owner, and no co-author line. Reference pages are written by a small model and checked against the interface.

## Building and landing

- Linux: `clang++-23` with libc++, see [QUICKSTART](../QUICKSTART.md). With `NIMBLECAS_BUILD_STORE=<folder>` a new folder takes objects that were
  compiled before from a store by content (`cmake/keep_bmi.py`).
- Gates, all eight before every landing: `coupling.py`, `policy_check.py`, `fuzz_tests.py check`, `catalog.py check`, `catalog.py duplicates`,
  `bindings.py check`, `module_links.py`, `reference_pages.py`, all in `scripts/`.
- A new module needs: tests with reference values from a named source, a fuzz test, a page, a row in `docs/Index.md`, its links in `CMakeLists.txt`, then
  `bindings.py write` and `catalog.py write`.
- The owner's PC has the scripts for this in the folder `nc-tools` beside the repository, with a copy in the folder of the open work on the NAS:
  `gather.sh` makes a batch from branches, `land.sh` tests it on Linux and ships it, `ship.sh` pushes and syncs, `nascheck.sh` compares the
  NAS with `main`. `nc-agent-brief.md` there has all rules for agents.

## Mistakes not to repeat

- Two builds in one folder at the same time: the result cannot be trusted.
- git merges `CMakeLists.txt` and `docs/Index.md` without a word and wrongly: blocks inside one another, rows twice or lost. Look at both after each merge.
- Expected values from memory, or adjusted to our own output. They prove nothing.
- A tolerance taken from the error seen on Linux. Take it from the claim of the module, with room for a factor of 10.
- A test that fails beside others and passes alone is usually a time limit; make the test faster.
- Stopping processes by name, which hits those of others. Use the process id.
- Believing "completed successfully". Check what arrived.
