# PC-91295 · Fourteen intervals are necessary and sufficient

**Proposed full solution for expert review**  
Zongzheng Zhang · Tsinghua University

In third-order universal decoupling of a qubit from an arbitrary finite bath, 13 or fewer intervals cannot work. The argument allows arbitrary qubit unitaries and positive durations. Combined with the known 14-interval construction this gives $N_3=14$.

**Start with [the general proof](quaternion.md).** A rank deficit in a real 16-dimensional covariance forces a preferred input axis. The image of this axis must be collinear by a geometric lemma on paths with at most six edges. The remaining vector excursions require at least fourteen intervals.

- [Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091295/) and [Huai-Ming Yu's proposal #11416](https://github.com/OpenRSI-Foundation/physics-commons/issues/11416). The exact 14-interval sequence and the earlier 10-interval lower bound are due to the proposal.
- [Second proof of the geometric lemma](alternate.md) and [initial Pauli lemma](pauli.md).
- [Certificate program](verify.py), [second expansion](alternate.py), [expected output](check_output.txt) and [research log](log.md).

[Proof-to-code map](CERTIFICATES.md) · [Independent interpolation](interpolate.js) · [Redacted tool events](trace/session.jsonl) · [Scope of the export](trace/manifest.json)

## Reproduction

Use Python 3.10 or newer with the standard library. The additional coefficient comparison requires Node.js 18 or newer (also tested on 16.9.1).

```sh
python -I -B verify.py
python -I -B alternate.py
python -I -B compare.py
```

The programs check the finite algebra in the proof, including two different polynomial tests for the geometric obstruction and the exact word expansion for the upper bound. Read the analytic steps separately. No proof-assistant or independent expert verification is claimed. OpenAI Codex assisted with derivation, code and writing.
