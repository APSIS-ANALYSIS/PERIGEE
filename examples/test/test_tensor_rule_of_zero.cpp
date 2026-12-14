#include "SymmTensor4_3D.hpp"
#include <array>
#include <iostream>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

template<typename T, std::size_t N>
void check_value_semantics( const std::array<double, N> &initial )
{
  static_assert( std::is_trivially_copy_constructible<T>::value &&
      std::is_trivially_copy_assignable<T>::value &&
      std::is_trivially_move_constructible<T>::value &&
      std::is_trivially_move_assignable<T>::value &&
      std::is_trivially_destructible<T>::value,
      "Fixed-size vectors and tensors should have trivial special members." );

  T source;
  if( source.to_std_array() != initial )
    throw std::runtime_error("Unexpected default components");

  auto expected = initial;
  for( int i=0; i<static_cast<int>(N); ++i )
    source(i) = expected[i] = i + 1;

  T copy(source);
  T assigned;
  assigned = source;
  source(0) = -1.0;
  if( copy.to_std_array() != expected || assigned.to_std_array() != expected )
    throw std::runtime_error("Copy did not preserve independent components");

  T moved(std::move(copy));
  T target;
  target = std::move(assigned);
  if( moved.to_std_array() != expected || target.to_std_array() != expected )
    throw std::runtime_error("Move changed components");

  T &alias = target;
  target = alias;
  target = std::move(alias);
  std::vector<T> values{target, moved};
  values.reserve(values.capacity() + 1);
  for( const auto &value : values )
    if( value.to_std_array() != expected )
      throw std::runtime_error("Self-assignment or relocation changed components");
}

int main()
{
  constexpr Vector_3 v(1.0, 2.0, 3.0);
  constexpr Vector_3 copy(v);
  static_assert( copy.x() == 1.0 && copy.y() == 2.0 && copy.z() == 3.0,
      "Vector copies must work in constant expressions." );

  check_value_semantics<Vector_3, 3>({});
  check_value_semantics<Tensor2_3D, 9>({{1,0,0, 0,1,0, 0,0,1}});
  check_value_semantics<SymmTensor2_3D, 6>({{1,1,1, 0,0,0}});

  // The fourth-order identity is a 9 by 9 identity in row-major storage.
  std::array<double, 81> identity{};
  for( int i=0; i<9; ++i ) identity[10*i] = 1.0;
  check_value_semantics<Tensor4_3D>(identity);

  // Packed Voigt storage uses half weights for the three shear components.
  std::array<double, 21> symmetric{};
  symmetric[0] = symmetric[6] = symmetric[11] = 1.0;
  symmetric[15] = symmetric[18] = symmetric[20] = 0.5;
  check_value_semantics<SymmTensor4_3D>(symmetric);

  std::cout << "All five vector and tensor types passed.\n";
  return 0;
}
