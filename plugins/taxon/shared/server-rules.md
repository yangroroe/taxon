# monster2 rules (shared server)

Teammates and the user's boss run their own jobs here, some of them other Claude sessions.

- Never kill, signal, renice or modify a process you did not start. Only touch your own processes, and only ones you started.
- Stop a job by its exact PID (`kill <PID>`), recorded with `echo $!` when you start it. Never `pkill -f` / `killall`
  with a name pattern: it can match other users' jobs, or the user's own interactive runs (VS Code, `screen`).
- Any `ps` / `pgrep` lookup gets `-u $(whoami)`. Wait for a job with `while kill -0 <PID>; do sleep 60; done`.
- Never read, edit, move or delete files outside your own home directory. Other homes on this server are
  group-readable; that is not permission to read them.
- Before a big job: `free -g` and `uptime`. 192 cores, ~2 TB RAM. Keep `N_THREADS` moderate (32 default; up to
  48–64 when the load is low). annot RUN 1 on ~500k cells needs tens of GB of RAM.
- Never run any part of the pipeline: the user runs it manually. Suggest the command and offer to run it; start it only if the user then says yes, and stop a job only if they ask. Before starting, check that the
  same script is not already running (`ps -u $(whoami) -o pid,etime,cmd | grep <ds>`), since the user often runs it
  from VS Code or `screen`.
- Large h5ad files (5–15 GB each): do not create extra copies; ask before deleting any.
