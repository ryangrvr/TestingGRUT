# Contact-writing feasibility reference

4 December 2026. [Frozen test](CONTACT_TEST_SPEC.md) · [Raw outcomes](CONTACT_RESULTS.json) · [Replay](contact_writer.py)

The stationary reference produces a written contact and moves the record excitation out of the mode required by the reverse write. For a supplied eligible pair it passes the continuous 0.95 target in each declared window. Identically coupled candidates share the mature weight equally under the stated single-contact resource. The calculation uses standard quantum walk dynamics and a supplied internal record transport register.

| Internal record modes $R$ | Window | Rigorous lower bound for $P_{\rm away}$, rounded down | Lowest sampled value in the window |
|---:|---:|---:|---:|
| 64 | $[12,16]$ | $0.9687499999$ | $0.9981574$ |
| 128 | $[12,32]$ | $0.9687499999$ | $0.9981574$ |
| 256 | $[12,64]$ | $0.9687499999$ | $0.9981574$ |

In the transport-cut control the written probability is $\tfrac14(1-\cos(\sqrt2 t))^2$ and the joint written and empty-entry probability is exactly zero. The source couples to one normalized entry superposition even if the active write is expressed in a basis of many degenerate modes. A large unused register capacity leaves the same three-state accessible block.

## Derivation of the operating window

Order the sites of the contact register as $0$ for vacant, $1$ for provisional, and $j+2$ for written with excitation at record mode $j$. The declared generator is the unit adjacency of a path on $R+2$ sites, initialized at site zero. In the open half-line limit, reflection of the full-line kernel across site $-1$ gives
$$
\psi_k(t)=(-i)^k\big[J_k(2t)+J_{k+2}(2t)\big]
       =(-i)^k(k+1)J_{k+1}(2t)/t.
$$
The away effect excludes sites $0,1,2$. The identity $\sum_{n=-\infty}^{\infty}J_n(2t)^2=1$ follows from the norm of the full-line Fourier propagator. Hence $\|P_{k<3}\psi(t)\|\le 3/(\sqrt2\,t)$. [Continuous-time walk reference](https://arxiv.org/abs/quant-ph/0409042)

For the finite end, sever the half-line bond between sites $R+1$ and $R+2$. Conjugation by $e^{\mu X}$, with $X|k\rangle=k|k\rangle$, bounds the norm of the Hermitian growth part of the transformed generator by $2\sinh\mu$. From the localized start, the norm of both endpoint amplitudes taken together is bounded by $e^{-\mu(R+1)+2s\sinh\mu}$ at time $s$. The cut operator takes only those amplitudes and has unit norm on them. Duhamel bounds the resulting vector difference at time $t$ by $t\,e^{-\mu(R+1)+2t\sinh\mu}$. At $\mu=1$ the largest allowance in the three registered windows is $2.029\times10^{-11}$. Combining it with the half-line bound gives the certified lower bounds above. The finite sine propagation and sparse exponentiation agree within $3.17\times10^{-13}$ in state-vector norm.

The record link comes from a physical exchange between modes. The path is an internal register of a supplied contact. The maturation result consumes that register space. A finite reversible system can return the excitation to the entry mode at later times. The theorem gives an operating interval for the instantaneous effect.

## Equivalent candidate links

For $m$ identical contacts, label the provisional state $|m_\ell\rangle$ and its record states $|b_{\ell,j}\rangle$. Coupling the single vacant state to each provisional state at $1/\sqrt m$ gives a unit coupling to the normalized symmetric sum. Subsequent identical block terms preserve the symmetric subspace and restrict there to the original single-contact chain. At every time the summed away probability equals the one-contact value, and each candidate has exactly $1/m$ of it. At $t=16$ with eight candidates the replay gives total away weight $0.9996891962$ and weight $0.1249611495$ for a specified candidate. This is a conditional result for physically equivalent contacts and a single shared activation. A selective encounter needs a physically distinguishable condition established by the law or its preparation.

## Replay

Run in this directory with Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0.

~~~sh
sha256sum -c SHA256SUMS
out=$(mktemp)
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -B contact_writer.py --output "$out"
cmp CONTACT_RESULTS.json "$out"
~~~

The two in-house runs were byte identical. The archived builder check compares two propagation methods and verifies the symmetry and transport-cut controls.
