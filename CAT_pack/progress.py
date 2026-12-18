from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable

from rich import filesize
from rich.console import Console
from rich.progress import BarColumn, Progress, ProgressColumn, Task, TextColumn, TimeElapsedColumn
from rich.progress_bar import ProgressBar
from rich.text import Text

from .utils.logging import Report, Status


@dataclass()
class Step:
    """
    A simple dataclass currently acting like a dictionary that stores the
    name of the step and reuse, if reuse is true it will use user provided data
    """
    name: str
    supplied: bool = False
    citation: str | None = None
    runner: Callable[[Any, Report], Any] | None = None
    result: Any = None
    parent: str | None = None
    display_name: str | None = None
    unit: str | None = None
    total: int | None = 1

    def __str__(self) -> str:
        return self.name

SKIPPED_STYLE = "dim white"
COMPLETED_STATUSES = (Status.COMPLETE, Status.SUPPLIED)
DONE_STATUSES = (*COMPLETED_STATUSES, Status.SKIPPED)


class StatusBarColumn(BarColumn):
    def render(self, task: Task) -> ProgressBar:
        state = task.fields.get("state")
        width = None if self.bar_width is None else max(1, self.bar_width)
        total = max(0, task.total) if task.total is not None else None
        completed = max(0, task.completed)
        pulse = False
        style, complete_style, finished_style, pulse_style = (
            self.style, self.complete_style, self.finished_style, self.pulse_style,
        )

        if state is Status.SKIPPED:
            total, completed = 1, 1
            style = complete_style = finished_style = pulse_style = SKIPPED_STYLE
        elif state is Status.WAITING:
            total, completed = total or 1, 0
        elif state is Status.RUNNING:
            pulse = not (completed > 0 and total is not None and total > 0)
        elif not total:
            total, completed = 1, int(state in COMPLETED_STATUSES)

        return ProgressBar(
            total=total,
            completed=completed,
            width=width,
            pulse=pulse,
            animation_time=task.get_time(),
            style=style,
            complete_style=complete_style,
            finished_style=finished_style,
            pulse_style=pulse_style,
        )


class DetailsColumn(ProgressColumn):
    def render(self, task: Task) -> Text:
        state = task.fields["state"]
        unit = task.fields["step"].unit
        parts = [str(state)]
        if unit == "bytes":
            total = filesize.decimal(task.total) if task.total is not None else "?"
            parts.append(f"{filesize.decimal(task.completed)} / {total}")
        if unit and task.speed is not None and state is Status.RUNNING:
            speed = filesize.decimal(task.speed) if unit == "bytes" else f"{task.speed:,.1f} {unit}"
            parts.append(f"{speed}/s")
        style = SKIPPED_STYLE if state is Status.SKIPPED else ""
        return Text(" | ".join(parts), style=style)


class GroupedProgress(Progress):
    def get(self):
        rows = []
        for task in self.tasks:
            step = task.fields["step"]
            if step.parent is None:
                rows.append(task)
                rows.extend(subtask for subtask in self.tasks if subtask.fields["step"].parent == step.name)
        yield self.make_tasks_table(rows)


@dataclass
class ProgressTracker:
    steps: list[Step]
    console: Console
    quiet: bool = False
    progress: Progress = field(init=False)
    tasks: dict[str, Task] = field(default_factory=dict, init=False)
    active: Task | None = field(default=None, init=False)
    last_update: float = field(default=0.0, init=False)
    current_step: Task = field(init=False, repr=False)

    def __post_init__(self) -> None:
        self.progress = GroupedProgress(
            TextColumn("{task.description}", markup=False),
            StatusBarColumn(bar_width=20),
            DetailsColumn(),
            TimeElapsedColumn(),
            console=self.console,
            disable=self.quiet,
            refresh_per_second=1,
            speed_estimate_period=60,
        )

        for step in self.steps:
            if step.parent and step.parent not in self.tasks:
                self.add(Step(step.parent))
            self.add(step, total=step.total, visible=step.parent is None)

        for name, task in self.tasks.items():
            if subprocesses := self.subprocesses(name):
                self.progress.update(task.id, total=len(subprocesses))

    def add(self, step: Step, total=1, visible=True) -> None:
        label = step.display_name or step.name
        self.progress.add_task(
            f"  {label}" if step.parent else label,
            total=total,
            start=False,
            visible=visible,
            step=step,
            state=Status.WAITING,
        )
        self.tasks[step.name] = self.progress.tasks[-1]

    def subprocesses(self, name: str) -> list[Task]:
        return [task for task in self.tasks.values() if task.fields["step"].parent == name]

    def set(self, task: Task, status: Status, completed=None, total=None) -> None:
        if status is Status.RUNNING:
            self.progress.start_task(task.id)
        elif status is not Status.WAITING:
            self.progress.stop_task(task.id)
        self.progress.update(task.id, state=status, completed=completed, total=total)

    def _update_parent(self, parent: str, status: Status, task_visible: bool) -> None:
        subprocesses = self.subprocesses(parent)
        if not task_visible and status not in (Status.WAITING, Status.SKIPPED):
            for subprocess in subprocesses:
                self.progress.update(subprocess.id, visible=True)

        proc_states = [subprocess.fields["state"] for subprocess in subprocesses]
        count = sum(state in COMPLETED_STATUSES for state in proc_states)
        count += sum(
            subprocess.percentage / 100
            for subprocess in subprocesses
            if subprocess.fields["state"] is Status.RUNNING
        )

        if Status.FAILED in proc_states:
            parent_status = Status.FAILED
        elif Status.CANCELLED in proc_states:
            parent_status = Status.CANCELLED
        elif all(state is Status.SKIPPED for state in proc_states):
            parent_status = Status.SKIPPED
        elif all(state in DONE_STATUSES for state in proc_states):
            parent_status = Status.COMPLETE
            count = len(subprocesses)
        elif all(state is Status.WAITING for state in proc_states):
            parent_status = Status.WAITING
        else:
            parent_status = Status.RUNNING

        self.set(self.tasks[parent], parent_status, count)

    def update(self, name: str, status: Status, completed=0, total=None) -> None:
        task = self.tasks[name]
        if status is Status.RUNNING:
            self.current_step = task
        changed = status is not task.fields["state"]

        if status is Status.RUNNING:
            count = completed if total is not None else None
        else:
            total = None
            if status in COMPLETED_STATUSES:
                count = task.total
            elif status is Status.SKIPPED:
                count = 0
            else:
                count = None

        self.set(task, status, count, total)

        if parent := task.fields["step"].parent:
            self._update_parent(parent, status, task.visible)

        if changed:
            self.progress.refresh()

    def queue(self, paths: list[Path]) -> None:
        for path in paths:
            self.add(
                Step(str(path), parent="Downloading", display_name=path.name, unit="bytes"),
                total=None,
            )

    def report_download(self, path: Path, completed: int, total: int | None) -> None:
        task = self.tasks[str(path)]
        now = self.progress.get_time()
        if task is not self.active:
            self.finish(Status.COMPLETE)
            self.active, self.last_update = task, now - 0.5
        if completed > 0 and (total is None or completed < total) and now - self.last_update < 0.5:
            return
        self.set(task, Status.RUNNING, completed, total)
        self.last_update = now

    def finish(self, status: Status) -> None:
        if self.active is not None:
            self.set(self.active, Status.COMPLETE if self.active.finished else status)

    @contextmanager
    def display(self):
        with self.progress:
            status = Status.COMPLETE
            try:
                yield
            except KeyboardInterrupt:
                status = Status.CANCELLED
                raise
            except Exception:
                status = Status.FAILED
                raise
            finally:
                self.finish(status)

    def __call__(self, step, status, completed=0, total=None) -> None:
        self.update(step, status, completed, total)

    def progress_next(self) -> None:
        task = self.current_step
        self.update(
            task.fields["step"].name,
            Status.RUNNING,
            int(task.completed) + 1,
            task.total,
        )