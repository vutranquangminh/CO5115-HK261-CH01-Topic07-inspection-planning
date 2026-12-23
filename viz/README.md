# viz/ (TV5)

Animations and static figures of coverage plans, for the video and the report.

## Public functions

- `plot_plans(mesh, cands, Vis, plans, out, leg=None, title=None)`: final state of 1 to 4 plans side by side as a PNG,
  O(sum of path lengths + |F|).
- `animate_plans(mesh, cands, Vis, plans, out, leg=None, fps=15, seconds=12.0, title=None)`: all plans fly at the same
  speed, faces turn green when seen; `.gif` (Pillow) or `.mp4` (needs ffmpeg). Returns the number of frames.
- `web.scene_data(name, title, mesh, cands, Vis, plans, leg=None, tau=None, labels=None)` and
  `web.write_site(scenes, out, figures=(), summary=None)`: the interactive viewer page, O(sum of path lengths + |F|)
  per plan.

## Commands

```bash
make viz                                                   # after make study; uses results/tv5/chosen.json
make serve                                                 # viewer at http://localhost:8000/viz/ (PORT=...)
python -m viz --out results/tv5/viz [--config results/tv5/chosen.json] [--fps 15] [--seconds 12]
```

## Live demo for the video

`make demo PART=tv1` (`tv1` to `tv5`, or `all`) runs one member's part on solarPlant, seed 0, with the team settings, and
waits for Enter before each step. Without `make`: `python -m viz.demo tv1`. Pictures go to `results/demo/`.

## Outputs

`results/tv5/viz/corner.{gif,png}` (two-phase vs joint on the counterexample) and `box.{gif,png}` (two-phase greedy,
distance-aware greedy and ACO on the box scene, flight paths around the building). The PNGs are copied to
`report/figures/tv5/`. `results/tv5/viz/index.html` is the local web viewer: each scene replays the plans in an
interactive 3D view (play, scrub, speed, rotate with synced cameras, live coverage table), and a "Study results" tab
shows the study figures, the GIFs and `summary.md`. The page is self-contained (data inlined, canvas 2D drawing,
no external scripts), so it opens instantly and works offline. Without a config file, `lam = 1.0` and the `aco_joint` defaults are used.

## Real meshes

The box scene is synthetic. Two commands draw plans on the benchmark meshes with the real modules:

```bash
make demo-viz DEMO_MESH=BigBen                             # two-phase pipelines -> results/pipeline_demo/viz
python -m extensions.real_study --animate solarPlant       # joint methods, after the study -> results/tv5_real
```
