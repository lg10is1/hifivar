# Core container definitions

[简体中文](README.zh-CN.md)

`hifivar.def` builds the HiFiVar core from `python:3.12-slim-bookworm` and the
current source tree. Build it from the repository root:

```bash
apptainer build hifivar_0.1.0rc2.sif containers/hifivar.def
```

The core image contains no caller binaries, databases, references or PAV/
DeepVariant images. See `docs/containers.md` and `docs/deployment.md`.

---

[RC6 release and upgrade](../docs/rc6.md) · [Documentation index](../docs/index.md)
