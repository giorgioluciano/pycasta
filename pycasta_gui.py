"""PyCASTa desktop launcher: optional RCSB download, `pycasta run`, HTML report."""

import os
import queue
import re
import shutil
import subprocess
import sys
import threading
import tkinter as tk
import urllib.error
import urllib.request
import uuid
import webbrowser
from datetime import datetime
from pathlib import Path
from tkinter import filedialog, messagebox, ttk
from tkinter.scrolledtext import ScrolledText

MODELS = {
    "castp_protor": ("ProtOr (CASTp-like, probe 1.4)", "1.4"),
    "pycasta_universal": ("PyCASTa Universal (per-element baseline)", "0"),
    "castp_protor_se": ("ProtOr + selenium (SE)", "1.4"),
    "castp_protor_se_p": ("ProtOr + SE + phosphorus", "1.4"),
}
RCSB_URL = "https://files.rcsb.org/download/{code}.pdb"
PDB_CODE = re.compile(r"^[0-9][A-Za-z0-9]{3}$")


def find_pycasta():
    exe = Path(sys.executable).with_name("pycasta.exe" if os.name == "nt" else "pycasta")
    if exe.is_file():
        return [str(exe)]
    found = shutil.which("pycasta")
    if found:
        return [found]
    return [sys.executable, "-m", "pycasta"]


def download_pdb(code, dest_dir):
    """Download legacy-format PDB from RCSB; returns the saved path."""
    code = code.strip().lower()
    if not PDB_CODE.match(code):
        raise ValueError("Invalid PDB code: use 4 characters, e.g. 1fkf.")
    dest_dir.mkdir(parents=True, exist_ok=True)
    target = dest_dir / (code + ".pdb")
    req = urllib.request.Request(RCSB_URL.format(code=code), headers={"User-Agent": "pycasta-gui"})
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            data = resp.read()
    except urllib.error.HTTPError as exc:
        if exc.code == 404:
            raise RuntimeError(
                f"{code}: no legacy .pdb file on RCSB (entry missing, or only mmCIF is available)."
            )
        raise RuntimeError(f"RCSB download failed: HTTP {exc.code}.")
    except urllib.error.URLError as exc:
        raise RuntimeError(f"Network error: {exc.reason}")
    if b"ATOM" not in data and b"HETATM" not in data:
        raise RuntimeError(f"{code}: downloaded file has no coordinates.")
    tmp = target.with_suffix(".tmp")
    tmp.write_bytes(data)
    tmp.replace(target)
    return target


class PycastaWindow(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("PyCASTa")
        self.geometry("900x700")
        self.minsize(720, 560)
        self.events = queue.Queue()
        self.busy = False
        self.report = None
        self.run_pdb = None
        self.model = tk.StringVar(value="castp_protor")
        self.samples = tk.StringVar(value="0")
        self.probe = tk.StringVar(value=MODELS["castp_protor"][1])
        self.pdb = tk.StringVar()
        self.code = tk.StringVar()
        self.out = tk.StringVar(value=str(Path.home() / "pycasta_output"))
        self.status = tk.StringVar(value="Ready.")
        box = ttk.Frame(self, padding=15)
        box.pack(fill="both", expand=True)
        box.columnconfigure(1, weight=1)
        ttk.Label(box, text="PyCASTa", font=("Segoe UI", 20)).grid(row=0, column=0, sticky="w")
        ttk.Label(box, text="Radius model").grid(row=1, column=0, sticky="w", pady=8)
        combo = ttk.Combobox(box, textvariable=self.model, state="readonly", values=list(MODELS))
        combo.grid(row=1, column=1, sticky="ew")
        combo.bind("<<ComboboxSelected>>", self.on_model)
        self.desc = ttk.Label(box, text=MODELS["castp_protor"][0])
        self.desc.grid(row=1, column=2, sticky="w", padx=8)
        ttk.Label(box, text="PDB code (RCSB)").grid(row=2, column=0, sticky="w", pady=6)
        code_entry = ttk.Entry(box, textvariable=self.code, width=10)
        code_entry.grid(row=2, column=1, sticky="w", padx=8)
        code_entry.bind("<Return>", lambda _e: self.download())
        self.dl_button = ttk.Button(box, text="Download", command=self.download)
        self.dl_button.grid(row=2, column=2, sticky="w")
        ttk.Label(box, text="PDB file").grid(row=3, column=0, sticky="w", pady=6)
        ttk.Entry(box, textvariable=self.pdb).grid(row=3, column=1, sticky="ew", padx=8)
        ttk.Button(box, text="Browse...", command=lambda: self.browse("pdb")).grid(row=3, column=2)
        ttk.Label(box, text="Output folder").grid(row=4, column=0, sticky="w", pady=6)
        ttk.Entry(box, textvariable=self.out).grid(row=4, column=1, sticky="ew", padx=8)
        ttk.Button(box, text="Browse...", command=lambda: self.browse("out")).grid(row=4, column=2)
        ttk.Label(box, text="MC samples (0 or >= 2)").grid(row=5, column=0, sticky="w", pady=6)
        ttk.Entry(box, textvariable=self.samples, width=10).grid(row=5, column=1, sticky="w", padx=8)
        probe_box = ttk.Frame(box)
        probe_box.grid(row=5, column=2, sticky="w")
        ttk.Label(probe_box, text="Probe (A)").pack(side="left", padx=(0, 6))
        ttk.Entry(probe_box, textvariable=self.probe, width=6).pack(side="left")
        buttons = ttk.Frame(box)
        buttons.grid(row=6, column=0, columnspan=3, sticky="w", pady=12)
        self.start_button = ttk.Button(buttons, text="Run and open report", command=self.start)
        self.start_button.pack(side="left", padx=(0, 10))
        self.open_button = ttk.Button(buttons, text="Reopen last report", command=self.open_report, state="disabled")
        self.open_button.pack(side="left")
        self.view_button = ttk.Button(buttons, text="Open 3D viewer", command=self.open_viewer, state="disabled")
        self.view_button.pack(side="left", padx=(10, 0))
        ttk.Label(box, textvariable=self.status, wraplength=820).grid(row=7, column=0, columnspan=3, sticky="w")
        self.log = ScrolledText(box, height=15, state="disabled", font=("Consolas", 10))
        self.log.grid(row=8, column=0, columnspan=3, sticky="nsew", pady=(8, 0))
        box.rowconfigure(8, weight=1)
        self.protocol("WM_DELETE_WINDOW", self.close)
        self.after(100, self.poll)

    def on_model(self, _event=None):
        desc, probe = MODELS[self.model.get()]
        self.desc.configure(text=desc)
        self.probe.set(probe)

    def set_busy(self, busy):
        self.busy = busy
        state = "disabled" if busy else "normal"
        self.start_button.configure(state=state)
        self.dl_button.configure(state=state)

    def browse(self, key):
        if self.busy:
            return
        if key == "out":
            value = filedialog.askdirectory(parent=self)
        else:
            value = filedialog.askopenfilename(parent=self, filetypes=[("PDB", "*.pdb"), ("All", "*.*")])
        if value:
            (self.out if key == "out" else self.pdb).set(value)

    def download(self):
        if self.busy:
            return
        code = self.code.get().strip()
        if not PDB_CODE.match(code):
            messagebox.showerror("Invalid PDB code", "Use 4 characters, e.g. 1fkf.", parent=self)
            return
        dest = Path(self.out.get()).expanduser().resolve() / "downloads"
        self.set_busy(True)
        self.status.set(f"Downloading {code.lower()} from RCSB...")
        self.write(f"\nDOWNLOAD: {RCSB_URL.format(code=code.lower())}\n")
        threading.Thread(target=self.download_worker, args=(code, dest), daemon=True).start()

    def download_worker(self, code, dest):
        try:
            path = download_pdb(code, dest)
            self.events.put(("downloaded", path))
        except Exception as exc:
            self.events.put(("dl_error", str(exc)))

    def start(self):
        if self.busy:
            return
        try:
            pdb = Path(self.pdb.get()).expanduser().resolve()
            if not pdb.is_file():
                raise ValueError("Select an existing PDB file, or download one by code.")
            samples = int(self.samples.get())
            if samples < 0 or samples == 1:
                raise ValueError("Samples must be 0 or an integer >= 2.")
            try:
                probe = float(self.probe.get().strip().replace(",", "."))
            except ValueError:
                raise ValueError("Probe must be a number >= 0 (e.g. 1.4).")
            if not (0 <= probe < float("inf")):
                raise ValueError("Probe must be a finite number >= 0.")
            session = Path(self.out.get()).expanduser().resolve() / (
                "gui_" + datetime.now().strftime("%Y%m%d_%H%M%S") + "_" + uuid.uuid4().hex[:8]
            )
            session.mkdir(parents=True, exist_ok=False)
            cmd = find_pycasta() + [
                "run", str(pdb),
                "--radius-model", self.model.get(),
                "--probe-radius", str(probe),
                "--samples", str(samples),
                "--out", str(session),
            ]
        except Exception as exc:
            messagebox.showerror("Invalid input", str(exc), parent=self)
            return
        self.set_busy(True)
        self.report = None
        self.run_pdb = pdb
        self.open_button.configure(state="disabled")
        self.view_button.configure(state="disabled")
        self.status.set("Running...")
        self.write("\nSESSION: " + str(session) + "\n")
        threading.Thread(target=self.worker, args=(cmd, session), daemon=True).start()

    def worker(self, cmd, session):
        try:
            env = os.environ.copy()
            env["PYTHONUNBUFFERED"] = "1"
            env["PYTHONIOENCODING"] = "utf-8"
            with (session / "gui.log").open("w", encoding="utf-8") as logfile:
                head = "> " + subprocess.list2cmdline(cmd) + "\n"
                logfile.write(head)
                self.events.put(("log", head))
                with subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                      text=True, encoding="utf-8", errors="replace", env=env) as proc:
                    for line in proc.stdout:
                        logfile.write(line)
                        logfile.flush()
                        self.events.put(("log", line))
                    code = proc.wait()
            if code:
                raise RuntimeError(f"pycasta exited with code {code}.")
            reports = list(session.rglob("report.html"))
            if len(reports) != 1:
                raise RuntimeError(f"Expected one report.html, found {len(reports)}.")
            self.events.put(("done", reports[0]))
        except Exception as exc:
            self.events.put(("error", f"{exc}\nLog: {session / 'gui.log'}"))

    def write(self, text):
        self.log.configure(state="normal")
        self.log.insert("end", text)
        self.log.see("end")
        self.log.configure(state="disabled")

    def poll(self):
        for _ in range(200):
            try:
                kind, value = self.events.get_nowait()
            except queue.Empty:
                break
            if kind == "log":
                self.write(value)
            elif kind == "downloaded":
                self.set_busy(False)
                self.pdb.set(str(value))
                self.status.set("Downloaded: " + str(value))
                self.write("Saved: " + str(value) + "\n")
            elif kind == "dl_error":
                self.set_busy(False)
                self.status.set("Download failed.")
                self.write("ERROR: " + value + "\n")
                messagebox.showerror("Download failed", value, parent=self)
            elif kind in ("done", "error"):
                self.set_busy(False)
                if kind == "done":
                    self.report = value
                    self.open_button.configure(state="normal")
                    self.view_button.configure(state="normal")
                    self.status.set("Done: " + str(value))
                    self.open_report()
                else:
                    self.status.set("Run failed. See the log.")
                    self.write("\nERROR: " + value + "\n")
                    messagebox.showerror("Run failed", value, parent=self)
        self.after(100, self.poll)

    def open_viewer(self):
        if not (self.report and self.run_pdb):
            return
        try:
            session = next(q for q in self.report.parents if q.name.startswith("gui_"))
            found = list(session.rglob("results.json"))
            if len(found) != 1:
                raise RuntimeError(f"Expected one results.json, found {len(found)}.")
            script = Path(__file__).with_name("view_results.py")
            proc = subprocess.run(
                [sys.executable, str(script), "--results-dir", str(found[0].parent),
                 "--pdb", str(self.run_pdb), "--open"],
                capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=120)
            self.write(proc.stdout + proc.stderr)
            if proc.returncode:
                raise RuntimeError(proc.stderr.strip() or "view_results.py failed.")
        except Exception as exc:
            messagebox.showerror("Viewer failed", str(exc), parent=self)

    def open_report(self):
        if self.report and self.report.is_file():
            webbrowser.open(self.report.as_uri())

    def close(self):
        if self.busy:
            messagebox.showinfo("Busy", "Wait for the current task to finish before closing.", parent=self)
            return
        self.destroy()


def main():
    PycastaWindow().mainloop()


if __name__ == "__main__":
    main()
