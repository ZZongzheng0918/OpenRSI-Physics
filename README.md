# PC-91294 · Recovering spectra from a single dead-time scan

**Partial result for review**  
Zongzheng Zhang · Tsinghua University

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091294/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/11318) · [Proof](proof.md) · [Research log](log.md)

- For arbitrary even probability measures on the stated band, the rate jet through degree eight bounds the ambiguity of each ordered variance by $1/208$. The proof isolates an invariant by subtracting adjacent determinant coefficients.
- If the two channels share a common but unknown standardized fourth moment, the full exact rate identifies the pair within this class, even for distinct shapes with infinite support. A common monotone fourth-moment profile suffices.
- Two negative real zeros of the continued determinant give sharp one-channel variance brackets. If one channel is supported at zero or at the two band edges, the pair is identifiable even against unrestricted competitors.

The question for two arbitrary interior spectra remains open in this draft. These statements concern exact ensemble data. No numerical stability for analytic continuation is claimed.

Run `python -I -B verify.py` using the standard library. The [script](verify.py) checks the moment coefficients by direct integration of the two- and three-point Fredholm terms, then verifies the algebra for 100 scaled uniform examples in rational arithmetic. The scalar root examples use floating point. See [recorded output](check_output.txt).

The model, determinant representation and variance-to-spectrum implication are due to Xinglang Zhang and Zhiqing Cui in their [supporting note](https://github.com/DelicateNorman/dead-time-spectrum-pair/blob/4f92c063215b8b2f6ddc10fa30c1de5d82b12442/proof.md). OpenAI Codex assisted with derivation, code and writing.
