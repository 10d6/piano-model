# Piano Model — notes for Claude

Piano Model is a synth built on synthkit (the `synthkit/` submodule, pinned).
The owner plays it and gives feedback; Claude writes the code and opens PRs.
The owner tests via the PR's GitHub Pages preview, and installs the plugin zips
from CI at milestones.

## This synth

A **physically modelled** piano: strings, hammer, bridge, dampers and soundboard
simulated from their physics. The path from the board to the microphones is the one stage fitted
straight to the recordings (`tools/fit_path.py`); fitted tables change with the model, so after a
change to the strings or hammer, re-measure and refit it (then the knock), as MODEL.md describes. **[`docs/PLAN.md`](docs/PLAN.md) is the plan**:
read it first, and update it in the same PR when a milestone changes what
comes after.

- **Strict physics** (the owner's decision): no recorded audio in the signal
  path — no samples, recorded strikes or soundboard responses, no noise shaped
  from recordings. Recordings only fit parameters and score the result. If a
  weakness looks unfixable that way, raise it with the owner; don't work
  around it quietly. (Milestone 11's fitted voicing, the one exception, was
  removed in milestone 12: the owner's blind tests rated it worse.) Judge every
  change to the sound by a short blind A/B with the owner
  (`tools/listen/make_cross_test.py`): the distance doesn't order piano-model's
  builds as he does.
- **Data** comes from [10d6/instrument-research](https://github.com/10d6/instrument-research)
  (the KB is `docs/piano/piano_physical_modeling_kb.md`; measurements in
  `data/struck_string_measurements/`; Iowa audio in `audio/iowa_mis/piano/`).
  Clone it beside this repo; never copy its audio here. Generated tables
  record the research commit they came from.
- **The goal is a convincing piano, not a copy of Iowa's** (the owner's decision, PLAN.md §9): what counts is
  what real pianos share (`tools/realism.py`) and the owner's blind ratings, with another real Steinway B (93) as the mark.
- **Reference piano**: the Iowa MIS Steinway B; VCSL pianos (CC0) second.
- **The plugin is what counts; the browser is a demo** (for quick development and for players to
  preview sounds). Performance is always worth improving, but never shape the model, its tools or
  its accuracy around browser speed. Speed targets are native (PLAN.md §6). Don't rewrite code
  to chase a benchmark: write the model clearly, and optimise only when the native target needs
  it. The browser build uses WebAssembly SIMD (a free compiler flag).
- **What's modelled and how it was checked** is [`docs/MODEL.md`](docs/MODEL.md): update it
  with every change to the sound, with the measurement that justified it.
- [10d6/piano](https://github.com/10d6/piano) is the sample-fitted sibling on
  the same kit: borrow its tools and lessons (`docs/MODEL.md`,
  `docs/TESTING.md`, `tools/measure/perceptual.py`), not its Salamander data.

## Ground rules

1. **`synthkit/API.md` is the contract.** Work in this repo needs only that
   page plus this repo. Don't read synthkit's source to build the synth; if
   the page is missing something, note it and fix the doc in a synthkit PR.
2. **Don't edit `synthkit/` here.** Kit changes go to the synthkit repo; this
   repo then moves the submodule to the new commit in its own PR.
3. **Real-time safety** (API.md §4a): no allocation, locks, I/O or exceptions
   in `start`, `release`, `render`, `processGlobal`, `processEvents`, `tune`,
   `allocateVoice`. Allocate in `prepare`. No `throw`/`catch` anywhere.
4. **Stable identifiers.** Parameter IDs, `synth.json` `id`, `pluginCode`,
   `vendorCode` and `bundleId` never change once released. Patches store real
   units.
5. **Verify by rendering** before every PR: `--check` passes, and listen to
   (or look at) the renders when the change is audible.
6. Escape hatches and custom state (API.md §4, §5a) are the way to do unusual
   things. A feature moves into the kit when a second synth needs it.
7. **Porting a browser sketch?** Use the Web Audio blocks (`sk::wa`, API.md
   §8a), which match the browser's nodes sample for sample, and compare the
   port's renders with the sketch's. Input from the page that isn't a
   parameter is a message (§9b); a look of the synth's own is `ui/page.js`
   (§9a), with `ui/style.css` for styling either page.

## Fresh workspace

A new session starts without the toolchains. Install them first (Ubuntu; the
same script CI uses):

```
git submodule update --init
synthkit/tools/ci/deps.sh native && synthkit/tools/ci/deps.sh web && synthkit/tools/ci/deps.sh plugin
```

Playwright/Chromium for the browser test: usually preinstalled (try
`NODE_PATH=$(npm root -g)`), else `npm install --no-save playwright@1.48.2 &&
npx playwright install --with-deps chromium`. synthkit's CLAUDE.md has more
(pluginval, a local JUCE checkout).

## Commands

```
cmake -S . -B build -G Ninja && cmake --build build
./build/piano_model_render --check . --out build/renders
./build/piano_model_render tests/chord.json --out x.wav
./build/piano_model_render --params
python3 synthkit/tools/stress.py build/piano_model_render 300 --keys 21-90   # random playing: every note must stop (keys above F#6 have no dampers)
python3 synthkit/tools/stress.py build/piano_model_render 50 --mode overlap --keys 21-90
./build/piano_model_physics                                     # the model's physics checks (CI)

# the model's data (needs numpy, scipy, pandas and an instrument-research checkout beside this repo)
python3 -I tools/fit_hammer.py ../instrument-research build x.json   # the rigid hammer alone (~1 min); the synth's is the --felt fit below
python3 -I tools/fit_hammer.py --linear ../instrument-research build tools/data/hammer_fit_linear.json
python3 -I tools/fit_hammer.py --absolute=1 --felt --nfev=300 --start=tools/data/hammer_fit.json ../instrument-research build tools/data/hammer_fit.json   # the hammer with its felt layer, against the absolute envelope too
python3 -I tools/make_tables.py ../instrument-research          # → src/PianoTables.h (checked in)
python3 -I tools/check_tone.py ../instrument-research build     # pp → ff change of tone against Iowa
python3 -I tools/fit_unison.py ../instrument-research build      # unison spread, polarisations, bridge (~30 min; --report to just score)
python3 -I tools/check_decay.py ../instrument-research build     # two-stage decay and beats through the synth, by piano_partials.py; the bridge's loss key by key (--write: trim it, run until it settles; then refit the path and knock)
python3 -I tools/fit_damper.py ../instrument-research build      # the damper against the VCSL Steinway B's releases (--grid: other splits)
python3 -I tools/measure_path.py ../instrument-research build x.csv --dyn=pp,mf,ff   # strings → microphones: Iowa's partials less the synth's (~1 min)
python3 -I tools/fit_path.py x.csv tools/data/path_fit.json --stages=1,2 --tilt --keep-filter   # gain and shelf per key (the level stays milestone 3's: ref_db; without --keep-filter the global filter too)
python3 -I tools/fit_knock.py ../instrument-research build --write   # the key's knock (Iowa's treble attacks); the release's against VCSL
python3 -I tools/fit_strike.py x.csv                             # the strike point from Iowa's missing partials (--write applies it)
python3 -I tools/check_pedal.py ../instrument-research build     # the sustain pedal against VCSL's pedal-up/down sets (--knock [--write]: the pedal's knock)
python3 -I tools/check_phantoms.py ../instrument-research build    # bass phantom partials against Iowa (--step=2 quicker; --write fits the bridge's share)
python3 -I tools/check_attack.py ../instrument-research build     # the attack's change of tone pp -> ff by band against Iowa (--write --q=...: the longitudinal modes' Q)
python3 -I tools/check_roughness.py ../instrument-research build   # the attack's roughness (the buzz) against Iowa (pip install mosqito)
python3 -I tools/listen/make_cross_test.py --research ../instrument-research --piano-repo ../10d6/piano --sal ../10d6/salamander --pm main=build/piano_model_render --pm old=<old build> --piano main=<10d6/piano build>/piano_render --out /tmp/listen/listen_cross.html   # blind test, both pianos (page and audio stay out of the repo)
python3 -I tools/gap.py ../instrument-research build --vcsl=../vcsl   # where the gap is: the real note's ingredients swapped in, with controls (another real Steinway B; PLAN.md §8), ~10 min
python3 -I tools/listen/make_gap_test.py --research ../instrument-research --vcsl ../vcsl --build build --out /tmp/listen/listen_gap.html   # its blind test (VCSL: instrument-research's tools/fetch_vcsl_pianos.sh)
python3 -I tools/realism.py ../instrument-research build --vcsl=../vcsl --cache=/tmp/real.csv   # where the synth falls outside what five real pianos do (PLAN.md §9): the guide to what's next; ~8 min, then ~1
python3 -I tools/listen/make_real_test.py --research ../instrument-research --vcsl ../vcsl --out /tmp/listen/listen_board.html --pm now=build --pm 'ring=build|{"board.body":1}'   # blind test of builds and settings, another real Steinway as the mark
python3 -I tools/listen/analyze.py /tmp/listen/listen_cross.json results.json   # ratings against the distance, each piano apart
python3 -I tools/score.py ../instrument-research build --json=x.json   # perceptual score, every Iowa key x pp/mf/ff (~20 min)
python3 -I tools/score.py --compare tools/data/score_m11.json x.json   # against the last milestone's score

# browser page (API.md §11)
cmake -S . -B build-web -G Ninja -DCMAKE_TOOLCHAIN_FILE=synthkit/cmake/wasm32-wasi.cmake && cmake --build build-web
node synthkit/web/test/browser-test.cjs build-web/web/piano_model.html build-web/test tests/chord.json
node synthkit/web/test/bench-web.cjs build-web/web/piano_model.html tests/chord.json   # browser speed

# plugins (API.md §12)
cmake -S . -B build-plugin -G Ninja -DSYNTHKIT_PLUGIN=ON -DSYNTHKIT_WEB_UI_DIR=$PWD/build-web/web && cmake --build build-plugin
```

## CI

Every PR: native checks, the browser page (Chromium test + browser-vs-native
comparison), a Pages preview linked on the PR, and plugin builds for Windows,
macOS and Linux (plugin check, pluginval, auval) with a zip per OS. A `v*` tag
publishes a release. The steps live in `synthkit/tools/ci/`.
