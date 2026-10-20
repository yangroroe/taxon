# monster2 rules (shared server)

Teammates and the maintainer's boss run their own jobs here, some of them other Claude sessions.

- Never kill, signal, renice or modify a process you did not start. Only touch `yylim` processes you started.
- Stop a job by its exact PID (`kill <PID>`), recorded with `echo $!` when you start it. Never `pkill -f` / `killall`
  with a name pattern: it can match other users' jobs, or the maintainer's own interactive runs (VS Code, `screen`).
- Any `ps` / `pgrep` lookup gets `-u yylim`. Wait for a job with `while kill -0 <PID>; do sleep 60; done`.
- Never read, edit, move or delete files outside `/home/ouyangjfc/home/yylim/`.
- Before a big job: `free -g` and `uptime`. 192 cores, ~2 TB RAM. Keep `N_THREADS` moderate (32 default; up to
  48–64 when the load is low). annot RUN 1 on ~500k cells needs tens of GB of RAM.
- Do not start, rerun or stop the pipeline on real data without the maintainer's go-ahead. Before starting, check that the
  same script is not already running (`ps -u yylim -o pid,etime,cmd | grep <ds>`), since the maintainer often runs it
  from VS Code or `screen`.
- Large h5ad files (5–15 GB each): do not create extra copies; ask before deleting any.
