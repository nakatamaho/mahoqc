# Water CASCI(4,4): two roots and their transition matrix

Two roots of the label of the ground state. Write the matrices of orders 1 and 2 of each root and the one-particle
transition matrix of the pair.

Run in a writable copy with the executables on `PATH`:

```bash
mahoqc-ci input.json > run.json
```

The files are described in `results.ci.density`: `roots[r].side_cars` and `transitions[0].side_car`. The active orbitals
are numbered 0 to 3 in the order of `results.ci.orbitals.active`; 0 and 1 are occupied in the reference. The three
inactive pairs are not in the matrices.

## One packed element by hand

`input.ci_rdm2_root0.bin` holds the order 2, $\Gamma^{PQ}_{RS}=\langle a_P^{\dagger}a_Q^{\dagger}a_Sa_R\rangle$. With $n=4$ the blocks of 0, 1 and
2 alpha indices have $\binom42=6$, $4\cdot4=16$ and 6 tuples, so their triangles have $6\cdot7/2=21$, $16\cdot17/2=136$ and 21
numbers, in all 178. Take the element that creates a pair in orbital 1 and annihilates one in orbital 2.

1. One alpha index: the middle block. It begins at number 21, counted from zero.
2. A tuple of one alpha orbital $a$ and one beta orbital $b$ has the number $a+4b$. Creation: $i=1+4\cdot1=5$. Annihilation:
   $j=2+4\cdot2=10$.
3. $i\le j$, so the number in the block is $i+j(j+1)/2=5+55=60$, and in the file $21+60=81$. The bytes begin at
   $8\cdot81=648$.

If $i>j$, exchange the two tuples: the matrix of one state is symmetric for real orbitals.

## One spin-summed element by hand

`input.ci_rdm2_sum_root0.bin` holds $\bar\Gamma^{pq}_{rs}$ at `[p, q, r, s]`, the first index fastest. Take `[0, 1, 0, 1]`: one
electron in orbital 0 and another in orbital 1, whatever their spins. Its place is $0+4(1+4(0+4\cdot1))=68$. It is the sum of
four packed elements, all on the diagonal, $i=j$:

| Spins of orbitals 0 and 1 | Block begins at | $i$ | Number in the packed file |
| --- | ---: | ---: | ---: |
| beta, beta | 0 | $\mathrm{pos}(0,1)=0$ | 0 |
| beta, alpha | 21 | $1+4\cdot0=1$ | $21+1+1=23$ |
| alpha, beta | 21 | $0+4\cdot1=4$ | $21+4+10=35$ |
| alpha, alpha | 157 | 0 | 157 |

Read both files and compare:

```python
import struct

def number(name, i):
    with open(name, "rb") as file:
        file.seek(8 * i)
        return struct.unpack("<d", file.read(8))[0]

packed, summed = "input.ci_rdm2_root0.bin", "input.ci_rdm2_sum_root0.bin"
print(number(packed, 81))
print(number(summed, 68), sum(number(packed, i) for i in (0, 23, 35, 157)))
```

For one determinant with both orbitals doubly occupied the four terms are 1 and the sum is 4; correlation makes it smaller.
The element `[1, 1, 2, 2]` is twice the packed element 81, because equal spins cannot share an orbital.

## The transition matrix

`input.ci_trdm1_root0_root1.bin` has the shape `[4, 4, 2]`: creation index, annihilation index, spin (alpha first), with
root 0 as the bra. Its trace vanishes because the roots are orthogonal. The common sign has no meaning, since each CI vector has an
arbitrary sign.

See the [manual](../../../docs/manual/mahoqc-ci.md#reduced-density-matrices).
