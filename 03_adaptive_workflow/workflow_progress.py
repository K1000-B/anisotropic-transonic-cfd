"""Publish workflow phases and launch independent observers."""

import json
import os
from pathlib import Path
import subprocess
import sys
import time


class WorkflowProgress:
    def __init__(self, run, stage, started):
        self.run = run
        self.started = started
        self.enabled = True
        self.state = dict(stage=stage, pid=os.getpid(), cycle=0, subiteration=0, step=0,
                          completed_cycles=0, phase="preparing", status="running",
                          cfd_seconds=0., remeshing_seconds=0., directory="baseline")

    def update(self, **values):
        self.state.update(values)
        if not self.enabled:
            return
        now = time.perf_counter()
        self.state.update(elapsed_seconds=now - self.started, updated_at=time.time())
        temporary = self.run / "workflow_progress.tmp"
        try:
            temporary.write_text(json.dumps(self.state) + "\n", encoding="utf-8")
            temporary.replace(self.run / "workflow_progress.json")
        except OSError as error:
            self.enabled = False
            print(f"Warning: workflow progress is unavailable: {error}", file=sys.stderr, flush=True)

    def launch(self, *arguments):
        """The child inherits neither the terminal input nor its signal group."""
        script = Path(__file__).with_name("workflow_monitor.py")
        try:
            with (self.run / "monitoring.log").open("a", encoding="utf-8") as log:
                subprocess.Popen(
                    [sys.executable, "-B", str(script), str(self.run), *arguments],
                    stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT,
                    start_new_session=True,
                )
        except OSError as error:
            print(f"Warning: could not start workflow monitor: {error}", file=sys.stderr, flush=True)
