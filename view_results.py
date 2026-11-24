"""Build a local 3D viewer from an existing CAST analysis and PDB."""

import argparse
import hashlib
import json
import math
import webbrowser
from pathlib import Path


HTML = r"""<!doctype html>
<html lang="it">
<head>
<meta charset="utf-8">
<title>PyCASTa — risultati 3D</title>
<style>
body {margin:0;font:15px system-ui;background:#101722;color:#e6edf3}
aside {position:absolute;left:0;top:0;bottom:0;width:290px;
       padding:20px;overflow:auto;box-sizing:border-box}
#viewer {position:absolute;left:290px;right:0;top:0;bottom:0}
h1 {font-size:23px}
label {display:block;margin:12px 0}
select,button {padding:8px;margin:5px 0;width:100%;box-sizing:border-box}
pre {white-space:pre-wrap;font:13px system-ui;line-height:1.7}
small {display:block;line-height:1.5;color:#afbdd0}
#error {color:#ff9999;white-space:pre-wrap}
</style>
</head>
<body>
<aside>
<h1>PyCASTa 3D</h1>
<small id="summary"></small>
<label>Regione<select id="region"></select></label>
<label><input type="checkbox" id="protein" checked> Proteina</label>
<label><input type="checkbox" id="hetero" checked> HETATM non acqua</label>
<label><input type="checkbox" id="boundary" checked> Supporto della regione</label>
<label><input type="checkbox" id="mouths" checked> Bocche — arancione</label>
<label>Opacità supporto
<input id="opacity" type="range" min="0.1" max="1" step="0.05" value="0.45">
</label>
<button id="reset">Vista completa</button>
<pre id="details"></pre>
<small>
Supporti triangolati diagnostici: non superfici molecolari analitiche.
Il volume del supporto non è il volume fisico della tasca.
Gli HETATM non acqua non identificano necessariamente un unico ligando.
<br><br>Trascina per ruotare; rotella per ingrandire.
</small>
<p id="error"></p>
</aside>
<div id="viewer"></div>
<script id="payload" type="application/json">__PAYLOAD__</script>
<script src="https://3Dmol.org/build/3Dmol-min.js"></script>
<script>
try {
    if (!window.$3Dmol) {
        throw new Error("Libreria 3D non caricata. Controllare Internet.");
    }
    const data = JSON.parse(document.getElementById("payload").textContent);
    const el = id => document.getElementById(id);
    const viewer = $3Dmol.createViewer(el("viewer"), {
        backgroundColor: "#101722"
    });
    viewer.addModel(data.pdb, "pdb");

    const colors = ["#49c6e5","#a78bfa","#70db93","#ffcf66","#f58fb4"];
    const select = el("region");
    select.add(new Option("Tutte le regioni", "all"));
    data.regions.forEach((r,i) => {
        select.add(new Option(
            "Regione " + r.region_id + " — " + r.classification,
            String(i)
        ));
    });
    el("summary").textContent =
        data.regions.length + " regioni · " +
        data.regions.reduce((n,r) => n+r.n_mouths,0) + " bocche";

    function mesh(shape,color,opacity) {
        if (!shape.faces.length) return;
        viewer.addCustom({
            vertexArr: shape.vertices.map(v => ({x:v[0],y:v[1],z:v[2]})),
            faceArr: shape.faces,
            color: color,
            opacity: opacity,
            side: $3Dmol.DoubleSide
        });
    }

    function draw() {
        viewer.setStyle({}, {});
        if (el("protein").checked) {
            viewer.setStyle(
                {hetflag:false},
                {cartoon:{color:"#9baec1"},line:{color:"#65798d"}}
            );
        }
        if (el("hetero").checked) {
            viewer.setStyle(
                {hetflag:true,not:{resn:["HOH","WAT","DOD"]}},
                {stick:{radius:0.2,colorscheme:"greenCarbon"}}
            );
        }
        viewer.removeAllShapes();
        const indices = select.value === "all"
            ? data.regions.map((_,i)=>i)
            : [Number(select.value)];

        indices.forEach(i => {
            const r = data.regions[i];
            if (el("boundary").checked) {
                mesh(r.mesh,colors[i % colors.length],
                     Number(el("opacity").value));
            }
            if (el("mouths").checked) {
                r.mouth_meshes.forEach(m => mesh(m,"#ff7300",0.95));
            }
        });

        if (select.value === "all") {
            el("details").textContent = "Seleziona una regione per i dettagli.";
        } else {
            const r = data.regions[Number(select.value)];
            const volume = r.tetrahedral_support_volume_A3;
            el("details").textContent =
                "Regione: " + r.region_id +
                "\nClasse: " + r.classification +
                "\nBocche: " + r.n_mouths +
                "\nVolume supporto: " +
                (typeof volume === "number" ? volume.toFixed(3) : "n/d") +
                " Å³";
        }
        viewer.render();
    }

    ["region","protein","hetero","boundary","mouths","opacity"]
        .forEach(id => el(id).addEventListener("input",draw));
    el("reset").onclick = () => { viewer.zoomTo(); viewer.render(); };
    window.addEventListener("resize",()=>viewer.resize());
    draw();
    viewer.zoomTo();
    viewer.render();
} catch (error) {
    document.getElementById("error").textContent = String(error);
}
</script>
</body>
</html>
"""


def read_obj(path):
    vertices = []
    faces = []
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        parts = line.split()
        if not parts:
            continue
        if parts[0] == "v":
            vertex = list(map(float, parts[1:4]))
            if len(vertex) != 3 or not all(map(math.isfinite, vertex)):
                raise ValueError(f"Invalid vertex: {path}")
            vertices.append(vertex)
        elif parts[0] == "f":
            indices = []
            for token in parts[1:]:
                index = int(token.split("/")[0])
                if index == 0:
                    raise ValueError(f"Invalid OBJ index: {path}")
                indices.append(
                    index - 1 if index > 0 else len(vertices) + index
                )
            for i in range(1, len(indices) - 1):
                faces.extend([indices[0], indices[i], indices[i + 1]])
    if any(i < 0 or i >= len(vertices) for i in faces):
        raise ValueError(f"OBJ index out of bounds: {path}")
    return {"vertices": vertices, "faces": faces}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", required=True, type=Path)
    parser.add_argument("--pdb", required=True, type=Path)
    parser.add_argument("--open", action="store_true")
    args = parser.parse_args()

    root = args.results_dir.resolve()
    result = json.loads(
        (root / "results.json").read_text(encoding="utf-8-sig")
    )
    manifest = json.loads(
        (root.parent.parent / "manifest.json").read_text(
            encoding="utf-8-sig"
        )
    )
    pdb_bytes = args.pdb.read_bytes()
    digest = hashlib.sha256(pdb_bytes).hexdigest()
    if digest != manifest["input_sha256"]:
        parser.error("PDB hash differs from the run manifest.")

    regions = []
    for region in result["regions"]:
        folder = root / f"region_{region['region_id']:03d}"
        mouths = sorted(folder.glob("mouth_*_support.obj"))
        if len(mouths) != region["n_mouths"]:
            parser.error(f"Mouth OBJ count mismatch: {folder}")
        regions.append({
            "region_id": region["region_id"],
            "classification": region["classification"],
            "n_mouths": region["n_mouths"],
            "tetrahedral_support_volume_A3":
                region["tetrahedral_support_volume_A3"],
            "mesh": read_obj(folder / "boundary_support.obj"),
            "mouth_meshes": [read_obj(path) for path in mouths],
        })

    payload = json.dumps(
        {
            "pdb": pdb_bytes.decode("utf-8-sig"),
            "regions": regions,
        },
        ensure_ascii=True,
        allow_nan=False,
    ).replace("<", r"\u003c")

    output = root / "viewer.html"
    output.write_text(
        HTML.replace("__PAYLOAD__", payload),
        encoding="utf-8",
    )
    print(f"VIEWER: {output}")
    if args.open:
        webbrowser.open(output.as_uri())


if __name__ == "__main__":
    main()