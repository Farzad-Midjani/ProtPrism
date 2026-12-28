"""Frozen desktop launcher and local origin (ProtPrism 12.0). Only stdlib dependencies here."""
import http.server, json, os, re, sys, shutil, secrets, subprocess, threading, time
import tempfile, traceback, zipfile, webbrowser, hashlib, ctypes, contextlib, platform
from pathlib import Path
# PyInstaller --windowed can provide None streams. Keep downloads and runtime logging safe.
if sys.stdout is None:
    sys.stdout = open(os.devnull, "w", encoding="utf-8")
if sys.stderr is None:
    sys.stderr = open(os.devnull, "w", encoding="utf-8")
BASE = Path(__file__).resolve().parent
WIN = os.name == "nt"
UV = BASE / ("uv.exe" if WIN else "uv")
if not getattr(sys, "frozen", False) and not UV.is_file() and shutil.which(UV.name):
    UV = Path(shutil.which(UV.name))
HOME = Path(os.environ.get("PROTPRISM_HOME") or os.environ.get("ATLAS_HOME") or Path(os.environ.get("LOCALAPPDATA", Path.home())) / "ProtPrism")
HOME.mkdir(parents=True, exist_ok=True)
LOG = HOME / "runtime.log"
CAT = json.loads((BASE / "catalog.json").read_text("utf-8"))
DEPS = ["torch==2.8.0", "transformers==4.57.6", "huggingface_hub==0.36.2",
        "numpy==1.26.4", "scipy==1.15.3", "sentencepiece==0.2.1", "requests>=2.32.5,<3",
        "psutil==7.1.3", "safetensors>=0.5.3,<1", "tokenizers>=0.22,<0.23", "filelock>=3.16,<4"]
DEMO = "NLYIQWLKDGGPSSGRPPPS"
FLAGS = getattr(subprocess, "CREATE_NO_WINDOW", 0)
ENV = os.environ.copy()
ENV.update(PROTPRISM_HOME=str(HOME), ATLAS_HOME=str(HOME), PYTHONUTF8="1", PYTHONIOENCODING="utf-8", NO_PROXY="127.0.0.1,localhost", no_proxy="127.0.0.1,localhost",
           UV_NO_PROGRESS="1", UV_HTTP_TIMEOUT="180", UV_PYTHON_INSTALL_DIR=str(HOME / "python"),
           UV_CACHE_DIR=str(HOME / "uv-cache"), UV_LINK_MODE="copy")
for key in ["PYTHONPATH", "PYTHONHOME", "VIRTUAL_ENV", "CONDA_PREFIX", "UV_PROJECT_ENVIRONMENT", "UV_PYTHON"]:
    ENV.pop(key, None)
if getattr(sys, "frozen", False):
    if WIN:
        ctypes.windll.kernel32.SetDllDirectoryW(None)
        ENV["PATH"] = os.pathsep.join(p for p in ENV.get("PATH", "").split(os.pathsep) if not p.startswith(str(BASE)))
    elif "LD_LIBRARY_PATH_ORIG" in ENV:
        ENV["LD_LIBRARY_PATH"] = ENV["LD_LIBRARY_PATH_ORIG"]
    else:
        ENV.pop("LD_LIBRARY_PATH", None)

def valid_input(data):
    key = data.get("key")
    if key not in CAT:
        raise ValueError("Select a model")
    lines = [x.strip() for x in str(data.get("seq", "")).splitlines() if x.strip()]
    if lines and lines[0].startswith(">"):
        lines = lines[1:]
    if any(">" in line for line in lines):
        raise ValueError("Enter one FASTA record per run")
    seq = "".join("".join(lines).split())
    if not seq.isascii():
        raise ValueError("Use one-letter amino acid symbols")
    seq = seq.upper()
    bad = set(seq) - set("ACDEFGHIKLMNPQRSTVWYX")
    if bad:
        raise ValueError("Unsupported symbols " + ", ".join(sorted(bad)[:8]) + ". Use the 20 standard amino acids or X.")
    if CAT[key].get("noX") and "X" in seq:
        raise ValueError("This checkpoint does not encode X. Use standard residues or select ESM-2.")
    if key == "fold" and "X" in seq:
        raise ValueError("A complete Cα trace requires known residues. Replace X or use an encoder.")
    cap = CAT[key]["limit"]
    if not 2 <= len(seq) <= cap:
        raise ValueError(f"Enter 2–{cap} residues. This input has {len(seq)}.")
    dev = data.get("device", "cpu")
    if dev not in ("cpu", "cuda"):
        raise ValueError("Select CPU or CUDA")
    rc = int(data.get("recycles", 0))
    if rc not in (0, 1, 2, 3):
        raise ValueError("Recycles must be between 0 and 3")
    direction = data.get("direction", "nc")
    if direction not in ("nc", "cn"):
        raise ValueError("Direction must be nc or cn")
    if direction == "cn" and not CAT[key].get("dirTokens"):
        raise ValueError("This checkpoint only supports N to C order")
    return dict(seq=seq[::-1] if direction == "cn" else seq, key=key, device=dev, recycles=rc if key == "fold" else 0, direction=direction)

def spec_path(dev):
    tag = hashlib.sha256(("3.12 " + str(DEPS) + dev + choose_torch_backend(dev)).encode()).hexdigest()[:10]
    v = HOME / ("runtime-" + dev + "-" + tag)
    return v, v / ("Scripts/python.exe" if WIN else "bin/python")

def choose_torch_backend(dev):
    """Select a PyTorch CUDA wheel that matches the installed NVIDIA driver.

    The launcher remains deterministic when ATLAS_TORCH_BACKEND is supplied.
    Without an override, nvidia-smi is queried locally and older drivers fall
    back to a compatible CUDA wheel or CPU instead of being locked to cu128.
    """
    if dev != "cuda":
        return "cpu"
    override = os.environ.get("ATLAS_TORCH_BACKEND", "").strip().lower()
    if override in {"cpu", "cu124", "cu126", "cu128"}:
        return override
    try:
        raw = subprocess.check_output(
            ["nvidia-smi", "--query-gpu=driver_version", "--format=csv,noheader,nounits"],
            stderr=subprocess.STDOUT, text=True, timeout=5)
        versions = []
        for line in raw.splitlines():
            token = line.strip().split(".", 1)[0]
            if token.isdigit():
                versions.append(int(token))
        driver = max(versions) if versions else 0
    except (OSError, subprocess.SubprocessError, ValueError):
        # A missing nvidia-smi is common in managed environments. cu124 has the
        # broadest driver compatibility among the CUDA wheels used here.
        return "cu124"
    if driver >= 570:
        return "cu128"
    if driver >= 560:
        return "cu126"
    if driver >= 550:
        return "cu124"
    return "cpu"

class Engine:
    def __init__(self):
        self.proc = None
        self.device = None
        self.stop = threading.Event()
        self.setup = None
        self.worker_lock = threading.Lock()
    def close(self):
        self.stop.set()
        for p in [self.proc, self.setup]:
            if p is not None and p.poll() is None:
                with contextlib.suppress(OSError):
                    p.terminate()
        for p in (self.proc, self.setup):
            if p is not None:
                with contextlib.suppress(Exception):
                    p.wait(timeout=2)
        self.proc = None
    def command(self, argv, log):
        if self.stop.is_set():
            raise InterruptedError("Stopped")
        p = self.setup = subprocess.Popen([str(a) for a in argv], cwd=HOME, env=ENV, stdin=subprocess.DEVNULL,
                                          stdout=log, stderr=subprocess.STDOUT, creationflags=FLAGS)
        if self.stop.is_set():
            p.terminate()
        result = p.wait()
        self.setup = None
        if result:
            raise RuntimeError("Runtime setup failed. Check your internet connection, available disk and Microsoft Visual C++ x64 runtime. Log in " + str(LOG))
    def ensure(self, dev, note, log):
        v, py = spec_path(dev)
        mark = v / ".atlas-ready"
        valid = False
        if py.is_file():
            try:
                self.command([py, "-I", "-c", "import sys; assert sys.version_info[:2]==(3,12)"], log)
                valid = True
                if mark.is_file():
                    return py
            except (OSError, RuntimeError):
                pass
        note(dict(phase="Preparing private Python 3.12 runtime", progress=1))
        if not valid:
            self.command([UV, "--no-config", "venv", "--python", "3.12", "--allow-existing", v], log)
        backend = choose_torch_backend(dev)
        note(dict(phase="Installing PyTorch and Transformers · " + backend + " · first " + dev.upper() + " use", progress=2))
        self.command([UV, "--no-config", "pip", "install", "--python", py, "--torch-backend",
                      backend, *DEPS], log)
        self.command([py, "-I", "-c", "import torch, numpy, scipy, sentencepiece, requests; from transformers import GPT2LMHeadModel,MixtralForCausalLM,AutoModelForCausalLM,EsmForMaskedLM,EsmForProteinFolding,AlbertModel,BertModel,T5EncoderModel"], log)
        mark.touch()
        return py
    def execute(self, job, note):
        with self.worker_lock:
            if self.stop.is_set():
                raise InterruptedError("Stopped")
            return self._execute(job, note)
    def _execute(self, job, note):
        dev = job["device"]
        with LOG.open("ab", buffering=0) as log:
            if self.proc is None or self.proc.poll() is not None or self.device != dev:
                if self.proc and self.proc.poll() is None:
                    self.proc.terminate()
                    self.proc.wait()
                py = self.ensure(dev, note, log)
                if self.stop.is_set():
                    raise InterruptedError("Stopped")
                self.device = dev
                self.proc = subprocess.Popen([str(py), "-I", "-u", str(BASE / "engine.py")], cwd=HOME, env=ENV,
                    stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=log, creationflags=FLAGS, bufsize=65536)
            p = self.proc
            if self.stop.is_set():
                self.close()
                raise InterruptedError("Stopped")
            p.stdin.write((json.dumps(job) + "\n").encode("ascii"))
            p.stdin.flush()
            for line in p.stdout:
                if not line.startswith(b"{"):
                    continue
                msg = json.loads(line)
                if "error" in msg:
                    raise RuntimeError(msg["error"])
                if msg.get("done"):
                    return msg.get("result")
                note(msg)
            raise RuntimeError("Engine stopped. Check available memory and the runtime log in " + str(LOG))

assets = {"reference.json": "reference.json", "": "index.html", "style.css": "style.css",
          "atlas.js": "atlas.js", "atlas.svg": "atlas.svg", "catalog.json": "catalog.json"}
types = {"html": "text/html; charset=utf-8", "css": "text/css; charset=utf-8", "js": "text/javascript; charset=utf-8",
         "svg": "image/svg+xml", "json": "application/json", "zip": "application/zip", "csv": "text/csv", "pdb": "chemical/x-pdb"}
prefix = "/" + secrets.token_urlsafe(24) + "/"
lock = threading.RLock()
engine = Engine()
status = {"busy": False, "generation": 0, "error": "", "phase": "Ready", "progress": 0, "loaded": "esm8"}
current = None
active_job = None
last_seen = time.monotonic()
active_clients = 0
shutting_down = threading.Event()

def begin(job):
    global engine
    with lock:
        if status["busy"]:
            raise ValueError("A trace is already running")
        if engine.stop.is_set():
            engine = Engine()
        generation = status["generation"] + 1
        status.update(busy=True, error="", phase="Starting", progress=0, key=job["key"], target=generation)
        temp = work / (secrets.token_hex(8) + ".zip")
        job["file"] = str(temp)
    def note(m):
        with lock:
            for a in ("received", "rate", "total", "eta"):
                status.pop(a, None)
            status.update(m)
    def work_loop(instance):
        global current, active_job
        try:
            instance.execute(job, note)
            with zipfile.ZipFile(temp) as arc:
                meta = json.loads(arc.read("trace.json"))
                if meta["seq"] != job["seq"] or meta["key"] != job["key"]:
                    raise ValueError("Trace did not match request")
            with lock:
                if instance.stop.is_set():
                    raise InterruptedError("Cancelled")
                old = current
                active_job = {k: job[k] for k in ("key", "seq", "device", "recycles", "direction")}
                current = temp
                status.update(generation=generation, loaded=job["key"], busy=False, progress=100, phase="Complete", error="")
            if old:
                with contextlib.suppress(OSError):
                    old.unlink()
        except Exception as e:
            cancelled = instance.stop.is_set()
            instance.close()
            with contextlib.suppress(OSError):
                temp.unlink()
            with lock:
                status.update(busy=False, phase="Cancelled" if cancelled else "Failed", error="" if cancelled else str(e))
    threading.Thread(target=work_loop, args=(engine,), daemon=True).start()

def compare(data):
    global engine
    with lock:
        if status["busy"] or not active_job or data.get("generation") != status["generation"]:
            raise ValueError("Select the active trace")
        src, site, letter = (data.get(k) for k in ("source", "site", "letter"))
        if any(type(x) is not int or not 0 <= x < len(active_job["seq"]) for x in (site, src)):
            raise ValueError("Select two aligned positions")
        if not isinstance(letter, str) or not re.fullmatch("[ACDEFGHIKLMNPQRSTVWYX]", letter):
            raise ValueError("Invalid comparison symbol")
        if engine.stop.is_set():
            engine = Engine()
        worker = engine
        job = dict(active_job, compare=True, site=site, source=src, letter=letter)
    result = worker.execute(job, lambda msg: None)
    with lock:
        if status["generation"] != data["generation"] or status["busy"]:
            raise ValueError("Superseded comparison")
    return result

def edge(data,op="edge"):
    global engine
    with lock:
        if status["busy"] or not active_job or data.get("generation") != status["generation"]:
            raise ValueError("This trace is no longer active.")
        if engine.stop.is_set():
            engine = Engine()
        worker = engine
        job = dict(active_job, matched=op=="matched",edge=op!="matched",replay=op=="replay")
        for key in (("site","which") if op=="matched" else ("site", "source", "block", "which")):
            if type(data.get(key)) is not int:
                raise ValueError("Invalid edge selection")
            job[key] = data[key]
        if data.get("patchLetter"):
            job["patchLetter"] = data.get("patchLetter")
            job["patchMode"] = data.get("patchMode", "value_only")
    result = worker.execute(job, lambda msg: None)
    with lock:
        if status["generation"] != data["generation"] or status["busy"]:
            raise ValueError("Superseded edge measurement")
    return result

def predict(data):
    global engine
    with lock:
        if status["busy"] or not active_job or data.get("generation") != status["generation"]:
            raise ValueError("The sequence has changed. Wait for the new model.")
        if engine.stop.is_set():
            engine = Engine()
        worker = engine
        job = dict(active_job, probe=True, mode=data.get("mode"), remove=data.get("remove"))
        for k in ("site", "block", "head", "unit"):
            v = data.get(k)
            if type(v) != int or not 0 <= v <= 100000:
                raise ValueError("Invalid selector")
            job[k] = v
        alpha = float(data.get("alpha", 0.0))
        if not -2.0 <= alpha <= 2.0:
            raise ValueError("Steering scale out of range")
        job["alpha"] = alpha
        job["scope"] = data.get("scope", "site")
        exp_v = int(data.get("expert", 0))
        if not 0 <= exp_v <= 64:
            raise ValueError("Invalid expert index")
        job["expert"] = exp_v
    output = worker.execute(job, lambda m: None)
    with lock:
        if status["generation"] != data["generation"] or status["busy"]:
            raise ValueError("Superseded query")
    return output

def run_scan(data):
    """Run a scan with status streaming while keeping /stop responsive.

    The POST remains open for the result, while ThreadingHTTPServer allows the
    browser's status poll and stop request to reach the same local process.
    """
    global engine
    with lock:
        if status["busy"] or not active_job or data.get("generation") != status["generation"]:
            raise ValueError("The sequence has changed. Wait for the new model.")
        if engine.stop.is_set():
            engine = Engine()
        worker = engine
        scan_catalog = CAT[active_job["key"]]
        causal_scan = bool(scan_catalog.get("causal")) or scan_catalog.get("kind") in ("gpt", "mixtral", "progen", "rita")
        requested = data.get("scanMode", "fast_prefix" if causal_scan else "masked_marginal")
        if requested not in ("fast_prefix", "exact_counterfactual", "masked_marginal"):
            raise ValueError("Unknown scan mode")
        job = dict(active_job, scan=True, scanMode=requested)
        status.update(busy=True, phase="Scanning sequence", progress=0, error="", scanMode=requested)
    def note(message):
        with lock:
            status.update(message)
            status["busy"] = True
    try:
        output = worker.execute(job, note)
    except Exception:
        with lock:
            cancelled = worker.stop.is_set()
            status.update(busy=False, phase="Cancelled" if cancelled else "Scan failed", progress=0 if cancelled else status.get("progress", 0))
        raise
    with lock:
        status.update(busy=False, phase="Scan complete", progress=100)
        if status["generation"] != data["generation"]:
            raise ValueError("Superseded scan")
    return output

def run_generate(data):
    global engine
    with lock:
        if status["busy"] or not active_job or data.get("generation") != status["generation"]:
            raise ValueError("The sequence has changed. Wait for the new model.")
        if engine.stop.is_set():
            engine = Engine()
        worker = engine
        context = data.get("context", active_job["seq"])
        if not isinstance(context,str) or not re.fullmatch("[ACDEFGHIKLMNPQRSTVWYX]+",context) or len(context) > CAT[active_job["key"]]["limit"]:
            raise ValueError("Invalid continuation")
        where = int(data.get("site", 0))
        if not 0 <= where < len(context):
            raise ValueError("Select an existing site")
        job = dict(
            active_job, generate=True, seq=context,
            site=int(data.get("site", 0)),
            steps=max(1, min(12, int(data.get("steps", 5)))),
            temperature=float(data.get("temperature", 1.0)),
            topP=float(data.get("topP", 1.0)),
            topK=int(data.get("topK", 20)),
            forcedAA=data.get("forcedAA"),
            seed=int(data.get("seed", 7)) % (2**32),
        )
    output = worker.execute(job, lambda m: None)
    with lock:
        if status["generation"] != data["generation"] or status["busy"]:
            raise ValueError("Superseded generation")
    return output

def run_sweep(data):
    global engine
    with lock:
        if status["busy"] or not active_job or data.get("generation") != status["generation"]:
            raise ValueError("The sequence has changed. Wait for the new model.")
        if engine.stop.is_set():
            engine = Engine()
        worker = engine
        if not 0 <= int(data.get("site", -1)) < len(active_job["seq"]):
            raise ValueError("Invalid query location")
        if not 1 <= int(data.get("block", 0)) <= CAT[active_job["key"]]["depth"]:
            raise ValueError("Invalid block")
        job = dict(
            active_job, sweep=True,
            site=int(data.get("site", 0)),
            block=int(data.get("block", 1)),
            mode=data.get("mode"),
            focus=data.get("focus"),
            scope=data.get("scope", "site"),
            temperature=float(data.get("temperature", 1.0)),
        )
    output = worker.execute(job, lambda m: None)
    with lock:
        if status["generation"] != data["generation"] or status["busy"]:
            raise ValueError("Superseded sweep")
    return output

def cached(c):
    folder = HOME / "hub" / c["repo"] / c["rev"]
    p = folder / c["weights"]
    try:
        if c.get("sha256"):
            return p.stat().st_size == c["size"]
        mf = folder / ".verified.json"
        if mf.is_file() and p.is_file() and p.stat().st_size > 1000:
            data = json.loads(mf.read_text("utf-8"))
            return c["weights"] in data
        return False
    except (OSError, ValueError):
        return False

class Handler(http.server.BaseHTTPRequestHandler):
    protocol_version = "HTTP/1.1"
    def log_message(self, *a):
        pass
    def respond(self, data, mime="application/json", download=None, code=200):
        stream = hasattr(data, "read")
        if not stream and not isinstance(data, bytes):
            data = json.dumps(data).encode()
        self.send_response(code)
        self.send_header("Content-Type", mime)
        self.send_header("Content-Length", str(os.fstat(data.fileno()).st_size if stream else len(data)))
        self.send_header("Connection", "close")
        self.send_header("Cache-Control", "no-store")
        self.send_header("Referrer-Policy", "no-referrer")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("X-Frame-Options", "DENY")
        self.send_header("Content-Security-Policy", "default-src 'self'; style-src 'self' 'unsafe-inline'; img-src 'self' data: blob:; object-src 'none'; frame-ancestors 'none'; base-uri 'none'; form-action 'none'")
        if download:
            self.send_header("Content-Disposition", 'attachment; filename="' + download + '"')
        self.end_headers()
        self.close_connection = True
        if stream:
            shutil.copyfileobj(data, self.wfile, 512 * 1024)
        else:
            self.wfile.write(data)
    def ok(self):
        return self.headers.get("Host") == host and self.path.startswith(prefix)
    def _drain_body(self):
        with contextlib.suppress(Exception):
            n = int(self.headers.get("Content-Length", "0"))
            if 0 < n <= 65536:
                self.rfile.read(n)
    def do_GET(self):
        global last_seen, active_clients
        if not self.ok():
            self.close_connection = True
            return self.send_error(404)
        last_seen = time.monotonic()
        path = self.path[len(prefix):].split("?", 1)[0]
        try:
            if path == "events":
                # Persistent SSE heartbeat: keeps the local server alive as long as any Atlas window is open
                self.send_response(200)
                self.send_header("Content-Type", "text/event-stream")
                self.send_header("Cache-Control", "no-store")
                self.send_header("Connection", "keep-alive")
                self.end_headers()
                with lock:
                    active_clients += 1
                try:
                    self.wfile.write(b": connected\n\n")
                    self.wfile.flush()
                    while not shutting_down.wait(12):
                        last_seen = time.monotonic()
                        self.wfile.write(b": ping\n\n")
                        self.wfile.flush()
                except (BrokenPipeError, ConnectionResetError, ConnectionAbortedError, OSError):
                    pass
                finally:
                    with lock:
                        active_clients = max(0, active_clients - 1)
                    self.close_connection = True
                return
            if path in assets:
                f = BASE / assets[path]
                return self.respond(f.read_bytes(), types[f.suffix[1:]])
            if path == "state":
                with lock:
                    info = dict(status, hasTrace=current is not None, cached=[k for k, c in CAT.items() if cached(c)],
                                ready=[d for d in ("cpu", "cuda") if (spec_path(d)[0] / ".atlas-ready").is_file()], home=str(HOME))
                return self.respond(info)
            match = re.fullmatch(r"run/(\d+)/(trace\.json|all\.zip|residues\.csv|fold\.pdb|(?:pae|contact|median|frequency|readout|finalNorm|next_logits)\.npy|\d{1,3}/(?:mlp|router|routerSoftmax|entropy|states|cosine|attention|flow|magnitude|signed|apc|rollout|values|attentionUpdate|mlpUpdate|fullAttention|fullRollout|fullMass|fullShare|fullSigned|head\d{1,2}|pair|distance)\.npy)", path)
            if not match:
                self.close_connection = True
                return self.send_error(404)
            gen, member = match.groups()
            with lock:
                if not current or int(gen) != status["generation"]:
                    self.close_connection = True
                    return self.send_error(409)
                handle = current.open("rb")
            with handle:
                name = "Atlas-" + str(status.get("loaded", "trace")) + "-" + gen
                if member == "all.zip":
                    return self.respond(handle, types["zip"], name + ".zip")
                with zipfile.ZipFile(handle) as arc:
                    try:
                        raw = arc.read(member)
                    except KeyError:
                        self.close_connection = True
                        return self.send_error(404)
                return self.respond(raw, types.get(member.split(".")[-1], "application/octet-stream"),
                                    name + "-" + member if member in ("fold.pdb", "residues.csv") else None)
        except (BrokenPipeError, ConnectionResetError, ConnectionAbortedError):
            self.close_connection = True
            return
        except Exception as exc:
            with LOG.open("a", encoding="utf-8") as f:
                traceback.print_exc(file=f)
            return self.respond({"error": str(exc)[:650]}, code=500)
    def do_POST(self):
        global last_seen
        if not self.ok() or self.headers.get("Origin") != "http://" + host or self.headers.get("X-ProtPrism") != "1":
            self._drain_body()
            self.close_connection = True
            return self.send_error(403)
        last_seen = time.monotonic()
        try:
            n = int(self.headers.get("Content-Length", "0"))
            if not 0 < n <= 32768:
                self._drain_body()
                raise ValueError("Input too long")
            data = json.loads(self.rfile.read(n))
            op = self.path[len(prefix):].split("?", 1)[0]
            if op == "run":
                begin(valid_input(data))
            elif op == "compare":
                return self.respond(compare(data))
            elif op in ("edge","matched","replay"):
                return self.respond(edge(data,op))
            elif op == "probe":
                try:
                    result = predict(data)
                except (RuntimeError, OSError, InterruptedError) as exc:
                    return self.respond({"error": str(exc)[:650]})
                return self.respond(result)
            elif op == "scan":
                try:
                    result = run_scan(data)
                except (RuntimeError, OSError, InterruptedError) as exc:
                    return self.respond({"error": str(exc)[:650]})
                return self.respond(result)
            elif op == "sweep":
                try:
                    result = run_sweep(data)
                except (RuntimeError, OSError, InterruptedError) as exc:
                    return self.respond({"error": str(exc)[:650]})
                return self.respond(result)
            elif op == "generate":
                try:
                    result = run_generate(data)
                except (RuntimeError, OSError, InterruptedError) as exc:
                    return self.respond({"error": str(exc)[:650]})
                return self.respond(result)
            elif op == "stop":
                with lock:
                    engine.close()
            elif op == "exit":
                shutting_down.set()
                self.respond({"ok": True})
                threading.Thread(target=server.shutdown, daemon=True).start()
                return
            else:
                self.close_connection = True
                return self.send_error(404)
            return self.respond({"ok": True})
        except (BrokenPipeError, ConnectionResetError, ConnectionAbortedError):
            self.close_connection = True
            return
        except Exception as e:
            return self.respond({"error": str(e)[:650]})

class LocalServer(http.server.ThreadingHTTPServer):
    daemon_threads = True
    allow_reuse_address = True
    request_queue_size = 128
    def handle_error(self, request, address):
        if issubclass(sys.exc_info()[0], (BrokenPipeError, ConnectionResetError, ConnectionAbortedError)):
            return
        with LOG.open("a", encoding="utf-8") as f:
            traceback.print_exc(file=f)

def open_window(url):
    if WIN:
        ui_profile = HOME / "ui-profile"
        ui_profile.mkdir(parents=True, exist_ok=True)
        for folder in ("PROGRAMFILES(X86)", "PROGRAMFILES", "LOCALAPPDATA"):
            if not os.environ.get(folder):
                continue
            for rel in ("Microsoft/Edge/Application/msedge.exe", "Google/Chrome/Application/chrome.exe"):
                binary = Path(os.environ[folder]) / rel
                if binary.is_file():
                    try:
                        subprocess.Popen([
                            str(binary),
                            "--app=" + url,
                            "--user-data-dir=" + str(ui_profile),
                            "--window-size=1520,980",
                            "--no-first-run",
                            "--no-default-browser-check",
                            "--disable-extensions",
                            "--disable-background-timer-throttling",
                            "--disable-renderer-backgrounding",
                            "--proxy-bypass-list=127.0.0.1;localhost",
                        ], env=ENV, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                        return
                    except OSError:
                        pass
    if not webbrowser.open(url):
        raise RuntimeError("Open a browser to " + url)

def check():
    if not all(re.fullmatch("[0-9a-f]{40}", obj["rev"]) and re.fullmatch("[0-9a-f]{64}", obj["sha256"][obj["weights"]]) for obj in CAT.values()):
        raise ValueError("Checkpoint catalog integrity test failed")
    for key, c in CAT.items():
        required = {c["weights"], "config.json", c["tok"]}
        if not required.issubset(c["sha256"]) or not all(
            re.fullmatch("[0-9a-f]{64}", digest) and Path(name).name == name
            for name, digest in c["sha256"].items()
        ):
            raise ValueError("Manifest error for " + key)
        if min(c["size"], c["heads"], c["depth"], c["width"], c["ff"]) < 1:
            raise ValueError("Invalid checkpoint dimensions")
    if len(CAT) < 17:
        raise ValueError("Model list incomplete")
    for f in [*assets.values(), "engine.py", UV]:
        if (BASE / f).stat().st_size < 100:
            raise ValueError("Missing " + str(f))
    if len(json.loads((BASE / "reference.json").read_text("utf-8"))[DEMO]["models"]) != 38:
        raise ValueError("Trp-cage ensemble incomplete")
    subprocess.run([str(UV), "--version"], env=ENV, creationflags=FLAGS, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)

def test_pair(job, probe, is_decoder):
    mode = "after" if is_decoder else "mask"
    def compute(**options):
        return engine.execute(dict(job, **options), lambda m: None)
    def close(a,b):
        return len(a) == len(b) and max(abs(x-y) for x,y in zip(a,b)) <= 3.e-4
    pair = compute(compare=True, site=5, source=2, letter="A")
    control = compute(compare=True, site=5, source=2, letter=DEMO[2])
    if not close(pair["logits"][-1], probe["logits"][-1]):
        raise RuntimeError("Comparison and readout used different contexts")
    if not control["identity"] or not close(control["logits"][-1], control["changedLogits"][-1]):
        raise RuntimeError("Identity control failed")
    effects = pair["effects"]
    if effects["rms"][0][pair["offset"]+2] <= 0 or effects["rms"][0][pair["offset"]+5] > 2.e-5:
        raise RuntimeError("Embedding locality failed")
    if not any(row[pair["offset"]+5] > 0 for row in effects["rms"][1:]):
        raise RuntimeError("No change reached the receiving site")
    split = pair["messageChange"]
    if not close([sum(p)+sum(q) for p,q in zip(split["weights"], split["values"])], effects["attention"]):
        raise RuntimeError("Source-level signed contributions did not add up")
    # At block 1 the only changed value vector belongs to the substituted residue.
    if max((abs(v) for i,v in enumerate(split["values"][0]) if i != effects["source"]), default=0.) > 2.e-5:
        raise RuntimeError("An unchanged embedding had a different first-block value")
    if any(max(abs(x) for x in row) > 2.e-5 for row in control["effects"]["rms"]):
        raise RuntimeError("Identity trace changed at an intermediate position")
    if is_decoder:
        if len(pair["inputIds"]) != pair["offset"] + 6 or effects["earlierCausalRMS"] > 2.e-5:
            raise RuntimeError("Prefix test failed")
    elif pair["vocab"][pair["inputIds"][pair["offset"]+5]] != "<mask>":
        raise RuntimeError("Incorrect held-out site")
    for what in ("head", "unit", "mlp"):
        sham = compute(probe=True, mode=mode, site=5, block=3, head=2, unit=10, remove=what, alpha=1.0)
        if not close(sham["logits"][-1], sham["ablated"][-1]):
            raise RuntimeError("Scale-one control failed for " + what)
    by_head = compute(edge=True, site=5, block=3, source=2, which=1)
    if not close(by_head["baseline"], probe["logits"][-1]) or abs(by_head["norms"][by_head["offset"]+2]-by_head["messageNormByHead"][1]) > 3.e-4:
        raise RuntimeError("Head-specific edge did not reconstruct")
    ctx = compute(matched=True, site=5, which=-1)
    ctx_h = compute(matched=True, site=5, which=1)
    check = compute(edge=True, replay=True, site=5, block=3, source=2, which=-1)
    if not close(ctx["logits"][-1],probe["logits"][-1]) or ctx["inputIds"]!=check["inputIds"]:
        raise RuntimeError("Prediction trace disagrees with direct readout")
    for run,ref in [(ctx,check),(ctx_h,by_head)]:
        row=run["rows"][2]
        if not close(row["magnitude"],ref["norms"]) or not close(row["attention"],ref["weights"]):
            raise RuntimeError("Prediction trace disagrees with edge measurement")
        if not all(abs(sum(l["share"])-1)<1.e-4 for l in run["rows"]):
            raise RuntimeError("Message mass failed normalization")
    if not all(close(x,y) for x,y in zip(ctx["logits"],check["depthScores"]["baseline"])):
        raise RuntimeError("The paired logit lens disagrees with the matched trace")
    if not close(check["removed"],check["depthScores"]["removed"][-1]) or not close(
        check["replay"]["heldLogits"],check["depthScores"]["held"][-1]):
        raise RuntimeError("Intervention plot endpoints disagree")
    if not close(check["baseline"],check["replay"]["shamLogits"]):
        raise RuntimeError("MLP identity control failed")
    return dict(matchedReadoutMaxAbs=ctx["readoutError"], matchedResidualMaxAbs=ctx["residualError"],
                signedClosureMaxAbs=max(l["closure"] for l in ctx["rows"]),
                heldMLPMaxAbs=check["replay"]["closureMaxAbs"],shamMaxAbs=check["replay"]["shamMaxAbs"],
                model=job["key"], closure=effects["maxClosureAbs"], earlier=effects["earlierCausalRMS"],
                control=True, readout=True, mode=mode, messageVectorError=split["vectorError"], messageProjectionError=split["projectionError"])

def write_check_report(report, meta):
    report.update(checkpoint=meta["checkpoint"]["repo"], revision=meta["checkpoint"]["rev"],
                  weightsSHA256=meta["checkpoint"]["sha256"][meta["checkpoint"]["weights"]],
                  versions={k:meta[k] for k in ("torch", "transformers", "numpy")},
                  traceChecks=meta["checks"], device=meta["device"], time=meta["time"],
                  steps=len(meta["layers"])-1, sequence=meta["seq"], substitution="Y3A", readPosition=6)
    if "--report" in sys.argv:
        path = Path(sys.argv[sys.argv.index("--report")+1])
        path.write_text(json.dumps(report, allow_nan=False, indent=2), encoding="utf-8")
    if sys.stdout:
        print(json.dumps(report), flush=True)

def main():
    global host, server, work, last_seen
    if "--check" in sys.argv:
        check()
        return
    if "--causal" in sys.argv:
        check()
        with tempfile.TemporaryDirectory(prefix="atlas-decoder-") as tmp:
            sample = Path(tmp) / "decoder.zip"
            try:
                job = dict(key="gpt", seq=DEMO, device="cpu", recycles=0, direction="nc", file=str(sample))
                engine.execute(job, lambda m: None)
                with zipfile.ZipFile(sample) as arc:
                    meta = json.loads(arc.read("trace.json"))
                    if arc.testzip() is not None or len(meta["layers"]) != CAT["gpt"]["depth"]+1 or meta["checks"]["futureMax"] > 1.e-6:
                        raise RuntimeError("Causal trace check failed")
                    import struct
                    blob = arc.read("next_logits.npy")
                    offset = 10 + int.from_bytes(blob[8:10], "little")
                    v = len(meta["vocab"])
                    ref = struct.unpack_from("<"+str(v)+"f", blob, offset + 5*v*4)
                q = engine.execute(dict(job, probe=True, mode="after", site=5, block=3, head=2, unit=10, remove="none"), lambda m: None)
                if q["observed"] != DEMO[6] or max(abs(a-b) for a,b in zip(q["logits"][-1], ref)) > 1.e-3:
                    raise RuntimeError("Full-chain causal logits disagree with the truncated prefix")
                report = test_pair(job, q, True)
                report.update(prefixMaxLogitError=max(abs(a-b) for a,b in zip(q["logits"][-1],ref)))
                write_check_report(report, meta)
            finally:
                engine.close()
        return
    if "--prepare" in sys.argv:
        check()
        with tempfile.TemporaryDirectory(prefix="atlas-check-") as tmp:
            sample = Path(tmp) / "test.zip"
            try:
                job = dict(key="esm8", seq=DEMO, device="cpu", recycles=0, direction="nc", file=str(sample))
                engine.execute(job, lambda m: print(m.get("phase", ""), m.get("progress", ""), flush=True) if sys.stdout else None)
                with zipfile.ZipFile(sample) as arc:
                    meta = json.loads(arc.read("trace.json"))
                    if arc.testzip() is not None or len(meta["layers"]) != 7 or meta["ref"]["pdb"] != "1L2Y":
                        raise RuntimeError("Reference check failed")
                    if meta["checks"]["projectionMaxRelative"] > 1.5e-4 or meta["checks"]["projectedBlocks"] != 6:
                        raise RuntimeError("Attention decomposition test failed")
                    for fn in ("3/fullSigned.npy", "3/fullShare.npy", "3/fullMass.npy", "2/fullRollout.npy", "1/values.npy", "3/signed.npy", "finalNorm.npy", "contact.npy", "1/mlp.npy", "1/entropy.npy", "1/flow.npy", "1/apc.npy", "1/rollout.npy", "frequency.npy", "6/head19.npy"):
                        if not arc.read(fn).startswith(b"\x93NUMPY"):
                            raise RuntimeError("Array test failed: " + fn)
                    l1 = meta["layers"][1]
                    if not l1.get("flowIn") or not l1.get("flowOut") or not l1.get("headStats") or not l1.get("pca3") or l1.get("meanDist") is None:
                        raise RuntimeError("Scientific telemetry missing")
                    if not meta.get("structHeads"):
                        raise RuntimeError("Structural head alignment missing")
                q = engine.execute(dict(job, probe=True, mode="mask", site=5, block=3, head=2, unit=10, remove="head", alpha=0.0), lambda m: None)
                if len(q["logits"]) != 7 or q["observed"] != "W" or q["logits"][-1] == q["ablated"][-1] or not q.get("dlaAttn") or not q.get("dlaMlp"):
                    raise RuntimeError("Live readout or branch logit test failed")
                pair = engine.execute(dict(job, edge=True, site=5, block=3, source=2, which=-1), lambda m: None)
                if pair["baseline"] == pair["removed"] or pair["reconstructionMaxAbs"] > 0.0002:
                    raise RuntimeError("Local message intervention test failed")
                paired = pair["propagation"]
                if len(paired["rms"]) != 7 or paired["priorMaxRMS"] > 2.e-5 or paired["rms"][3][pair["offset"] + 5] <= 0:
                    raise RuntimeError("Downstream residual check failed")
                if max(abs(x - y) for x, y in zip(pair["baseline"], q["logits"][-1])) > .0003:
                    raise RuntimeError("The paired pass disagrees with the masked baseline")
                report = test_pair(job, q, False)
                s = engine.execute(dict(job, scan=True), lambda m: None)
                if len(s["llr"]) != len(DEMO) or len(s["llr"][0]) != 20 or not s["pppl"]:
                    raise RuntimeError("Site likelihood scan check failed")
                # Compare the independently batched scan with the W6 held-out forward pass.
                row = q["logits"][-1]
                ref = row[q["vocab"].index("W")]
                scan_error = max(abs(v-(row[q["vocab"].index(aa)]-ref)) for v,aa in zip(s["llr"][5],s["aa"]))
                if scan_error > .002:
                    raise RuntimeError("W6 scan and single-site logits disagree")
                report.update(scanLogRatioError=scan_error)
                write_check_report(report, meta)
            finally:
                engine.close()
        return
    with tempfile.TemporaryDirectory(prefix="atlas-", ignore_cleanup_errors=True) as directory:
        work = Path(directory)
        server = LocalServer(("127.0.0.1", 0), Handler)
        host = "127.0.0.1:" + str(server.server_port)
        url = "http://" + host + prefix
        def monitor():
            while not shutting_down.wait(10):
                with lock:
                    clients = active_clients
                    busy = status["busy"]
                if clients > 0 or busy:
                    continue
                if time.monotonic() - last_seen > 180:
                    shutting_down.set()
                    server.shutdown()
                    return
        threading.Thread(target=monitor, daemon=True).start()
        begin(valid_input({"key": "esm8", "seq": DEMO, "device": "cpu"}))
        try:
            if "--headless" in sys.argv:
                if sys.stdout:
                    print(url, flush=True)
            else:
                open_window(url)
            server.serve_forever(poll_interval=.3)
        finally:
            shutting_down.set()
            engine.close()
            server.server_close()

if __name__ == "__main__":
    try:
        main()
    except Exception as err:
        with LOG.open("a", encoding="utf-8") as f:
            traceback.print_exc(file=f)
        if any(opt in sys.argv for opt in ("--check", "--prepare", "--causal")):
            if sys.stderr:
                traceback.print_exc(file=sys.stderr)
            raise SystemExit(1)
        if WIN:
            ctypes.windll.user32.MessageBoxW(None, str(err) + "\nLog: " + str(LOG), "ProtPrism", 16)
        raise
