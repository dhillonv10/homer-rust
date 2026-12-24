# HOMER parity harness

Scripts that compare homer-rs against HOMER v5.1 on the same inputs. They
expect HOMER built in `/home/user/reference/homer` (with `bin/` on `PATH`),
hg38 as one FASTA at `/home/user/reference/data/hg38.fa`, and the inputs of
each `tN/` directory under `/home/user/reference/data/tN/`. The inputs are
simulated (see `t4/gen.py`, `t9/sim.py`) and are not kept in the repository
because of their size.

* `checkall.sh` runs every suite and writes `status.txt`.
* `refq.sh` builds HOMER reference tag directories; it can be interrupted
  and restarted.
* `tm2.py` times a command (wall time, peak memory); `mkruns.py` collects the
  timings into `bench/runs.csv`.
