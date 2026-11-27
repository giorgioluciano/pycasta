"""Desktop launcher for the existing CAST CLI and local 3D viewer."""

import hashlib
import json
import os
import queue
import subprocess
import sys
import threading
import tkinter as tk
import uuid
import webbrowser
from datetime import datetime
from pathlib import Path
from tkinter import filedialog, messagebox, simpledialog, ttk
from tkinter.scrolledtext import ScrolledText

ROOT = Path(__file__).resolve().parent
REF = ROOT / "data" / "reference" / "1fkf_baseline"


class CastWindow(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("PyCASTa — calcolo e vista 3D")
        self.geometry("1000x730")
        self.minsize(780, 600)
        self.events = queue.Queue()
        self.busy = False
        self.viewer = None
        self.mode = tk.StringVar(value="pycasta_universal — PyCASTa Universal (baseline per elemento)")
        self.samples = tk.StringVar(value="0")
        self.probe = tk.StringVar(value="0")
        self.paths = {
            "pdb": tk.StringVar(value=str(REF / "1fkf.pdb")),
            "manifest": tk.StringVar(value=str(REF / "manifest.json")),
            "radii": tk.StringVar(value=str(REF / "radii_richards_vadar14_plus1p4.json")),
            "out": tk.StringVar(value=str(ROOT / "output_isolated_tests")),
        }
        self.status = tk.StringVar(value="Pronto. Nessun calcolo avviato.")
        box = ttk.Frame(self, padding=15)
        box.pack(fill="both", expand=True)
        box.columnconfigure(1, weight=1)
        ttk.Label(box, text="PyCASTa", font=("Segoe UI", 21)).grid(row=0, column=0, sticky="w")
        ttk.Label(box, text="Interfaccia research — motore esistente invariato").grid(row=0, column=1, sticky="w")
        ttk.Label(box, text="Percorso di calcolo").grid(row=1, column=0, sticky="w", pady=10)
        ttk.Combobox(box, textvariable=self.mode, state="readonly", values=["pycasta_universal — PyCASTa Universal (baseline per elemento)", "alpha41_opls — Alpha Shapes 4.1 (OPLS)", "vadar15_richards — VADAR 1.5 Richards (sperimentale)", "explicit — Raggi espliciti da manifest", "castp_protor \u2014 ProtOr radii (CASTp-like; use probe 1.4)"]).grid(row=1, column=1, sticky="ew")
        labels = [("pdb", "PDB per calcolo / vista 3D"), ("manifest", "Manifest (solo raggi espliciti)"), ("radii", "JSON raggi (solo raggi espliciti)"), ("out", "Cartella output")]
        for row, (key, label) in enumerate(labels, 2):
            ttk.Label(box, text=label).grid(row=row, column=0, sticky="w", pady=6)
            ttk.Entry(box, textvariable=self.paths[key]).grid(row=row, column=1, sticky="ew", padx=8)
            ttk.Button(box, text="Sfoglia…", command=lambda k=key: self.browse(k)).grid(row=row, column=2)
        ttk.Label(box, text="Campioni MC: 0 oppure >= 2").grid(row=6, column=0, sticky="w", pady=8)
        ttk.Entry(box, textvariable=self.samples, width=12).grid(row=6, column=1, sticky="w", padx=8)
        probe_box = ttk.Frame(box)
        probe_box.grid(row=6, column=2, sticky="w")
        ttk.Label(probe_box, text="Sonda (\u00c5)").pack(side="left", padx=(0, 6))
        ttk.Entry(probe_box, textvariable=self.probe, width=6).pack(side="left")
        note = ("PyCASTa Universal: raggi per elemento, non CAST (comportamento precedente). Alpha 4.1: lookup sperimentale da param.dat.\n"
                "VADAR 1.5: regole sorgenti, solo atomi pesanti; validazione sperimentale.\n"
                "Raggi espliciti: valori esatti del JSON; nessuna sonda aggiunta dall'interfaccia.\n"
                "Il PDB deve corrispondere al manifest nella modalità raggi espliciti.\n"
                "La vista 3D attuale richiede Internet per caricare la libreria grafica.")
        ttk.Label(box, text=note, wraplength=900).grid(row=7, column=0, columnspan=3, sticky="w", pady=10)
        buttons = ttk.Frame(box)
        buttons.grid(row=8, column=0, columnspan=3, sticky="w")
        self.start_button = ttk.Button(buttons, text="Calcola e apri 3D", command=self.start)
        self.start_button.pack(side="left", padx=(0, 10))
        self.open_button = ttk.Button(buttons, text="Riapri ultima vista 3D", command=self.open_viewer, state="disabled")
        self.open_button.pack(side="left")
        ttk.Label(box, textvariable=self.status, wraplength=900).grid(row=9, column=0, columnspan=3, sticky="w", pady=10)
        self.log = ScrolledText(box, height=15, state="disabled", font=("Consolas", 10))
        self.log.grid(row=10, column=0, columnspan=3, sticky="nsew")
        box.rowconfigure(10, weight=1)
        self.protocol("WM_DELETE_WINDOW", self.close)
        self.after(100, self.poll)

    def read_probe(self):
        text = self.probe.get().strip().replace(",", ".")
        try:
            value = float(text)
        except ValueError:
            raise ValueError("Sonda non valida: usare un numero >= 0 (es. 1.4).")
        if not (value >= 0 and value < float("inf")):
            raise ValueError("Sonda non valida: usare un numero finito >= 0.")
        return value

    def browse(self, key):
        if self.busy:
            return
        if key == "out":
            value = filedialog.askdirectory(parent=self)
        else:
            pattern = "*.pdb" if key == "pdb" else "*.json"
            value = filedialog.askopenfilename(parent=self, filetypes=[("Input", pattern), ("Tutti", "*.*")])
        if value:
            self.paths[key].set(value)

    def start(self):
        if self.busy:
            return
        try:
            samples = int(self.samples.get())
            if samples < 0 or samples == 1:
                raise ValueError("Usare samples=0 oppure un intero >=2.")
            paths = {k: Path(v.get()).expanduser().resolve() for k, v in self.paths.items()}
            for script in ("app.py", "view_results.py"):
                if not (ROOT / script).is_file():
                    raise ValueError(f"Script mancante: {ROOT / script}")
            if not paths["pdb"].is_file():
                raise ValueError("Selezionare un PDB esistente.")
            alternative = self.mode.get().startswith("explicit")
            if alternative and self.read_probe() != 0:
                raise ValueError("Raggi espliciti: la sonda non si applica, lasciare 0.")
            model = self.mode.get().split(" ")[0]
            radius_args = []
            if model in ("pycasta_universal", "alpha41_opls", "vadar15_richards", "castp_protor"):
                probe = self.read_probe()
                if probe is None:
                    return
                radius_args = ["--radius-model", model, "--probe-radius", str(probe)]
                if model == "alpha41_opls":
                    param = filedialog.askopenfilename(parent=self, title="Seleziona param.dat originale Alpha 4.1", initialdir=r"C:\tmp\alphashape\alpha-4.1-extracted\alpha-4.1\volbl-utilities", filetypes=[("Tabella", "*.dat"), ("Tutti", "*.*")])
                    if not param:
                        return
                    radius_args += ["--param-file", param]
            if alternative:
                for key in ("manifest", "radii"):
                    if not paths[key].is_file():
                        raise ValueError(f"File mancante: {paths[key]}")
                manifest = json.loads(paths["manifest"].read_text(encoding="utf-8-sig"))
                digest = hashlib.sha256(paths["pdb"].read_bytes()).hexdigest()
                if digest != manifest.get("input_sha256"):
                    raise ValueError("Il PDB non corrisponde all'hash del manifest selezionato.")
            session = paths["out"] / ("gui_" + datetime.now().strftime("%Y%m%d_%H%M%S") + "_" + uuid.uuid4().hex[:8])
            session.mkdir(parents=True, exist_ok=False)
            cmd = [sys.executable, "-u", str(ROOT / "app.py")]
            if alternative:
                cmd += ["radii", str(paths["manifest"]), "--radii-file", str(paths["radii"])]
            else:
                cmd += ["pdb", str(paths["pdb"]), "--alpha-squared", "0"] + radius_args
            cmd += ["--samples", str(samples), "--out", str(session)]
        except Exception as exc:
            messagebox.showerror("Input non valido", str(exc), parent=self)
            return
        self.busy = True
        self.viewer = None
        self.start_button.configure(state="disabled")
        self.open_button.configure(state="disabled")
        self.status.set("Calcolo in corso…")
        self.write("\nSESSIONE: " + str(session) + "\n")
        threading.Thread(target=self.worker, args=(cmd, paths["pdb"], session), daemon=True).start()

    def run_command(self, command, logfile):
        heading = "\n> " + subprocess.list2cmdline(command) + "\n"
        self.events.put(("log", heading))
        logfile.write(heading)
        env = os.environ.copy()
        env["PYTHONUNBUFFERED"] = "1"
        env["PYTHONIOENCODING"] = "utf-8"
        with subprocess.Popen(command, cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              text=True, encoding="utf-8", errors="replace", env=env) as process:
            for line in process.stdout:
                logfile.write(line)
                logfile.flush()
                self.events.put(("log", line))
            code = process.wait()
        if code:
            raise RuntimeError(f"Comando terminato con codice {code}. Consultare il log.")

    def worker(self, cmd, pdb, session):
        try:
            with (session / "gui.log").open("w", encoding="utf-8") as logfile:
                self.run_command(cmd, logfile)
                results = list(session.rglob("results.json"))
                if len(results) != 1:
                    raise RuntimeError(f"Atteso un results.json, trovati {len(results)}.")
                self.events.put(("status", "Calcolo completato. Generazione vista 3D…"))
                self.run_command([sys.executable, "-u", str(ROOT / "view_results.py"),
                                  "--results-dir", str(results[0].parent), "--pdb", str(pdb)], logfile)
                viewer = results[0].parent / "viewer.html"
                if not viewer.is_file():
                    raise RuntimeError("Il visualizzatore non ha prodotto viewer.html.")
            self.events.put(("done", viewer))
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
            elif kind == "status":
                self.status.set(value)
            elif kind in ("done", "error"):
                self.busy = False
                self.start_button.configure(state="normal")
                if kind == "done":
                    self.viewer = value
                    self.open_button.configure(state="normal")
                    self.status.set("Completato: " + str(value))
                    self.open_viewer()
                else:
                    self.status.set("Esecuzione interrotta con errore. Vedere il log.")
                    self.write("\nERRORE: " + value + "\n")
                    messagebox.showerror("Errore di esecuzione", value, parent=self)
        self.after(100, self.poll)

    def open_viewer(self):
        if self.viewer and self.viewer.is_file():
            webbrowser.open(self.viewer.as_uri())

    def close(self):
        if self.busy:
            messagebox.showinfo("Calcolo in corso", "Attendere il termine del calcolo prima di chiudere.", parent=self)
            return
        self.destroy()


if __name__ == "__main__":
    CastWindow().mainloop()
