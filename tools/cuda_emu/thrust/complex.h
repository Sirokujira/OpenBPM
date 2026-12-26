#pragma once
#include <complex>
#include <type_traits>
// thrust::complex は型の混在演算を昇格させる (std::complex はエラー)。それを補う
namespace std {
template<class T,class U> using emu_mix = enable_if_t<is_arithmetic<U>::value && !is_same<T,U>::value, common_type_t<T,U>>;
#define EMU_OP(op) \
template<class T,class U,class V=emu_mix<T,U>> complex<V> operator op(const complex<T>&a,U b){return complex<V>(a) op V(b);} \
template<class T,class U,class V=emu_mix<T,U>> complex<V> operator op(U a,const complex<T>&b){return V(a) op complex<V>(b);}
EMU_OP(+) EMU_OP(-) EMU_OP(*) EMU_OP(/)
#undef EMU_OP
}
namespace thrust { template<class T> using complex = std::complex<T>; using std::norm; using std::abs; using std::conj; using std::exp; using std::arg; using std::sqrt; }
