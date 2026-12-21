"""progress.py - one updating terminal line per lookup step, with the time left.

Time left for the step in progress comes from its own measured pace; the steps still to come are added from estimate.plan(),
which uses the library's averages and your earlier lookup times. When the output isn't a terminal (a log file), it writes a
plain line at every 10% instead of redrawing one line.
"""
import sys
import time


def fmt(s):
    s = max(0, int(round(s)))
    return f"{s // 3600} h {s % 3600 // 60:02d} min" if s >= 3600 else (f"{s // 60} min {s % 60:02d} s" if s >= 60 else f"{s} s")


class Progress:
    def __init__(self, label, total, seconds_hint, later=0.0, stream=None):
        self.label, self.total, self.hint, self.later = label, total, seconds_hint, later
        self.stream = stream or sys.stderr
        self.tty = hasattr(self.stream, "isatty") and self.stream.isatty()
        self.n, self.t0, self.last = 0, time.time(), -1
        utf = "utf" in (getattr(self.stream, "encoding", "") or "").lower()
        self.on, self.off = ("█", "░") if utf else ("#", "-")
        self._show()

    def step(self, k=1):
        self.n += k
        self._show()

    def _show(self):
        rate = (time.time() - self.t0) / self.n if self.n else self.hint     # measured pace once a lookup has finished
        left = (self.total - self.n) * rate
        f = int(24 * self.n / self.total) if self.total else 24
        line = (f"  {self.label:<27} [{self.on * f}{self.off * (24 - f)}] {self.n}/{self.total}  ~{fmt(left)} left"
                + (f"  (all lookups ~{fmt(left + self.later)})" if self.later >= 1 else ""))
        if self.tty:
            self.stream.write("\r" + line + "   ")
            if self.n >= self.total: self.stream.write("\n")
        elif self.n == 0 or self.n >= self.total or (10 * self.n // max(self.total, 1)) != self.last:
            self.stream.write(line + "\n")
        self.last = 10 * self.n // max(self.total, 1)
        self.stream.flush()
