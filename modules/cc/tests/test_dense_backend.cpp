// The dense backend of the tests against an independent form: integrals over
// spin orbitals, made by four one-index transformations of a tensor over spin
// AO functions, and antisymmetrized sums. Real and complex, exact integers.
#include "model.hpp"

namespace {
using namespace mahoqc;
using namespace mahoqc::cc;
using namespace mahoqc::cc::test;
using linalg::Matrix;
using linalg::Tensor4;

// Spin AO function mu + n * spin.
template <typename S> struct SpinModel {
    Index n;
    Tensor4<S> g; // (M N|L K), zero unless M, N and L, K have equal spins

    explicit SpinModel(const Model<S>& m) : n(m.n), g(2 * n, 2 * n, 2 * n, 2 * n) {
        for (Index a = 0; a < 2 * n; ++a) {
            for (Index b = 0; b < 2 * n; ++b) {
                for (Index c = 0; c < 2 * n; ++c) {
                    for (Index d = 0; d < 2 * n; ++d) {
                        if (a / n == b / n && c / n == d / n) {
                            g(a, b, c, d) = m.w(a % n, b % n, c % n, d % n);
                        }
                    }
                }
            }
        }
    }

    Matrix<S> spin_orbitals(Spin spin, linalg::ConstMatrixView<S> c) const {
        Matrix<S> m(2 * n, c.columns());
        for (Index j = 0; j < c.columns(); ++j) {
            for (Index mu = 0; mu < n; ++mu) {
                m(mu + (spin == beta ? n : 0), j) = c(mu, j);
            }
        }
        return m;
    }

    // Replaces the first index by the columns of c and moves it to the end.
    static Tensor4<S> turn(const Tensor4<S>& t, const Matrix<S>& c, bool conjugated) {
        Tensor4<S> r(t.dimension(1), t.dimension(2), t.dimension(3), c.columns());
        for (Index p = 0; p < c.columns(); ++p) {
            for (Index l = 0; l < t.dimension(3); ++l) {
                for (Index k = 0; k < t.dimension(2); ++k) {
                    for (Index j = 0; j < t.dimension(1); ++j) {
                        for (Index i = 0; i < t.dimension(0); ++i) {
                            const S x = conjugated ? conjugate<S>(c(i, p)) : c(i, p);
                            r(j, k, l, p) += x * t(i, j, k, l);
                        }
                    }
                }
            }
        }
        return r;
    }
    Tensor4<S> integrals(const Matrix<S>& p, const Matrix<S>& q, const Matrix<S>& r,
                         const Matrix<S>& s) const {
        return turn(turn(turn(turn(g, p, true), q, false), r, true), s, false);
    }
};

template <typename S> bool same(const std::vector<S>& a, const Tensor4<S>& b) {
    return std::ssize(a) == b.size() && std::equal(a.begin(), a.end(), b.data());
}

template <typename S>
void fock(const Model<S>& m, const SpinModel<S>& spin, const DenseBackend<S>& dense,
          const Orbitals<S>& a, const Orbitals<S>& b) {
    const Index n = m.n;
    for (const bool hermitian : {false, true}) {
        const Matrix<S> da = hermitian ? a.hermitian_density() : a.density();
        const Matrix<S> db = hermitian ? b.hermitian_density() : b.density();
        Matrix<S> d(2 * n, 2 * n);
        for (Index i = 0; i < n; ++i) {
            for (Index j = 0; j < n; ++j) {
                d(i, j) = da(i, j);
                d(n + i, n + j) = db(i, j);
            }
        }
        const auto f = fock_of<S>(dense, da, db);
        bool other = false;
        for (Index p = 0; p < 2 * n; ++p) {
            for (Index q = 0; q < 2 * n; ++q) {
                if (p / n != q / n) {
                    continue;
                }
                // h + sum <P L||Q K> D(K, L), and with the density transposed
                // in the exchange part.
                S sum = m.h(p % n, q % n), wrong = sum;
                for (Index l = 0; l < 2 * n; ++l) {
                    for (Index k = 0; k < 2 * n; ++k) {
                        sum += (spin.g(p, q, l, k) - spin.g(p, k, l, q)) * d(k, l);
                        wrong += spin.g(p, q, l, k) * d(k, l) - spin.g(p, k, l, q) * d(l, k);
                    }
                }
                const Matrix<S>& block = f[static_cast<std::size_t>(p / n)];
                check(block(p % n, q % n) == sum, "dense fock: spin orbitals");
                check(!hermitian || block(q % n, p % n) == conjugate<S>(sum),
                      "dense fock: Hermitian");
                other = other || sum != wrong;
            }
        }
        // A real symmetric density cannot show the transposition.
        check(other == (!hermitian || Model<S>::complex), "dense fock: exchange is resolved");
    }

    // tr F D = sum <I|h|I> + sum <IJ||IJ> for a determinant, from `block`.
    const auto f = fock_of<S>(dense, a.hermitian_density(), b.hermitian_density());
    const std::array<const Orbitals<S>*, 2> c{&a, &b};
    const std::array<Spin, 2> spins{alpha, beta};
    S trace(0), sum(0);
    for (std::size_t s = 0; s < 2; ++s) {
        const Matrix<S> density = c[s]->hermitian_density();
        for (Index i = 0; i < n; ++i) {
            for (Index j = 0; j < n; ++j) {
                trace += f[s](i, j) * density(j, i);
                sum += m.h(i, j) * density(j, i);
            }
        }
        for (std::size_t t = 0; t < 2; ++t) {
            const auto k = tagged(c[s]->occupied, hole), l = tagged(c[t]->occupied, hole);
            const Index o1 = k.matrix.columns(), o2 = l.matrix.columns();
            const auto direct = block_of<S>(dense, spins[s], spins[t], {k, k, l, l});
            for (Index i = 0; i < o1; ++i) {
                for (Index j = 0; j < o2; ++j) {
                    sum += direct[static_cast<std::size_t>(i + o1 * (i + o1 * (j + o2 * j)))];
                    if (s == t) {
                        sum -= direct[static_cast<std::size_t>(i + o1 * (j + o1 * (j + o1 * i)))];
                    }
                }
            }
        }
    }
    check(trace == sum, "dense fock: energy of a determinant");
}

template <typename S> void run() {
    const Index n = 3;
    const Model<S> m(n, 21);
    const SpinModel<S> spin(m);
    const DenseBackend<S> dense(m.h.view(), m.w);
    const Orbitals<S> a(n, {2, 1}, 22), b(n, {1, 2}, 23);
    fock<S>(m, spin, dense, a, b);
    const auto before = dense.requests();
    check(before.fock == 3 && before.block == 4 && before.pair_ladder == 0, "requests: fock");

    Index pairs = 0, slices = 0;
    const std::array<const Orbitals<S>*, 2> c{&a, &b};
    const std::array<Spin, 2> spins{alpha, beta};
    for (std::size_t s = 0; s < 2; ++s) {
        for (std::size_t t = 0; t < 2; ++t) {
            const Orbitals<S>&x = *c[s], &y = *c[t];
            const auto so = [&](std::size_t electron, const Matrix<S>& k) {
                return spin.spin_orbitals(spins[electron], k.view());
            };
            // (a i|k c) and (k c|b j): each slot conjugated or not, each class.
            check(same(block_of<S>(dense, spins[s], spins[t],
                                   {tagged(x.x_virtual, particle), tagged(x.y_occupied, hole),
                                    tagged(y.occupied, hole), tagged(y.virtuals, particle)}),
                       spin.integrals(so(s, x.x_virtual), so(s, x.y_occupied), so(t, y.occupied),
                                      so(t, y.virtuals))),
                  "dense block: spin orbitals");
            check(same(block_of<S>(dense, spins[s], spins[t],
                                   {tagged(x.occupied, hole), tagged(x.virtuals, particle),
                                    tagged(y.x_virtual, particle), tagged(y.y_occupied, hole)}),
                       spin.integrals(so(s, x.occupied), so(s, x.virtuals), so(t, y.x_virtual),
                                      so(t, y.y_occupied))),
                  "dense block: spin orbitals");

            for (Index k = 0; k < y.occupied.columns(); ++k) {
                ++slices;
                const Matrix<S> column = copy<S>(y.y_occupied.view().block(0, k, n, 1));
                check(same(slice_of<S>(dense, spins[s], spins[t], x.x_virtual, x.virtuals,
                                       y.x_virtual, y.y_occupied, k),
                           spin.integrals(so(s, x.x_virtual), so(s, x.virtuals), so(t, y.x_virtual),
                                          so(t, column))),
                      "dense hole_slice: spin orbitals");
            }

            Integers<S> draw(24);
            std::vector<Matrix<S>> amplitudes;
            for (int pair = 0; pair < 3; ++pair, ++pairs) {
                amplitudes.push_back(draw.matrix(x.virtuals.columns(), y.virtuals.columns(), 2));
            }
            const auto q =
                ladder_of<S>(dense, ladder_request<S>(spins[s], spins[t], x, y, amplitudes));
            for (std::size_t part = 0; part < 4; ++part) {
                const Matrix<S>& l1 = part < 2 ? x.x_virtual : x.occupied;
                const Matrix<S>& l2 = part % 2 == 0 ? y.x_virtual : y.occupied;
                const Tensor4<S> g =
                    spin.integrals(so(s, l1), so(s, x.virtuals), so(t, l2), so(t, y.virtuals));
                for (std::size_t pair = 0; pair < amplitudes.size(); ++pair) {
                    for (Index i = 0; i < l1.columns(); ++i) {
                        for (Index j = 0; j < l2.columns(); ++j) {
                            S sum(0);
                            for (Index e = 0; e < x.virtuals.columns(); ++e) {
                                for (Index f = 0; f < y.virtuals.columns(); ++f) {
                                    sum += g(i, e, j, f) * amplitudes[pair](e, f);
                                }
                            }
                            check(q[pair][part](i, j) == sum, "dense pair_ladder: spin orbitals");
                        }
                    }
                }
            }
        }
    }
    const auto& r = dense.requests();
    check(r.fock == 3 && r.block == before.block + 8 && r.pair_ladder == 4 && r.pairs == pairs &&
              r.hole_slice == slices,
          "requests: counts");
}
} // namespace

int main() {
    try {
        establish_numerical_context({.mpfr_precision_bits = 256});
        run<Binary32>();
        run<Binary64>();
        run<ComplexBinary32>();
        run<ComplexBinary64>();
#if defined(MAHOQC_ENABLE_BINARY128)
        run<Binary128>();
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        run<MultiPrecision>();
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
