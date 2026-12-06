// Arkadijs Slobodkins
// Uppsala, 2024

#pragma once

#include <algorithm>
#include <cassert>
#include <iomanip>
#include <iostream>
#include <memory>
#include <type_traits>
#include <sstream>
#include <typeinfo>
#include <utility>
#include <vector>

#include "c_headers.hpp"
#include "base.hpp"
#include "gpu_wrappers.h"
#include "memoryMeasurement.h"
#include "real_type.h"


#define TENSOR_STATIC_ASSERT_DIMENSION() \
   static_assert(sizeof...(Ints) == dim, \
                 "index dimension must be equal to the dimension of the array")


template <typename T, index_t dim>
class Tensor;


template <typename T, index_t dim>
class GpuTensor;


template <typename T>
using Vector = Tensor<T, 1>;

template <typename T>
using Matrix = Tensor<T, 2>;

template <typename T>
using GpuVector = GpuTensor<T, 1>;

template <typename T>
using GpuMatrix = GpuTensor<T, 2>;


template <typename TensorType1, typename TensorType2>
__host__ __device__ bool same_extents(const TensorType1& A, const TensorType2& B) {
   GPU_HOST_ASSERT(A.dimension() == B.dimension());
   for(index_t d = 0; d < A.dimension(); ++d) {
      if(A.extent(d) != B.extent(d)) {
         return false;
      }
   }
   return true;
}


template <typename T, index_t dim>
class Tensor : private IndexBase<T, dim> {
public:
   using size_type = index_t;
   using value_type = T;

   using IndexBase<T, dim>::dimension;
   using IndexBase<T, dim>::size;
   using IndexBase<T, dim>::bytes;
   using IndexBase<T, dim>::extent;
   using IndexBase<T, dim>::extents;


   ////////////////////////////////////////////////////////////////////////////////////////////////
   template <typename... Ints>
   Tensor(T* data, Ints... ext) : IndexBase<T, dim>{ext...},
                                  data_{data} {
   }


   Tensor(T* data, const Extents<dim>& ext) : IndexBase<T, dim>{ext}, data_{data} {
   }

   template <typename U, typename... Ints>
   Tensor(U* source, Ints... ext) {
      set(source, ext...);
   }


   Tensor() = default;
   // shallow copy of data
   Tensor(const Tensor&) = default;
   Tensor& operator=(const Tensor&) = default;


   void AllocateHost(const Extents<dim>& ext) {
      IndexBase<T, dim>::SetExtents(ext);
      ASSERT_GPU(GPU_MALLOC_HOST(&data_, size() * sizeof(T)));
      TensorMemoryTracker::add_host(static_cast<size_t>(size()) * sizeof(T));
   }


   template <typename... Ints>
   void AllocateHost(Ints... ext) {
      AllocateHost(Extents<dim>{ext...});
   }


   void FreeHost() {
      TensorMemoryTracker::remove_host(static_cast<size_t>(size()) * sizeof(T));
      IndexBase<T, dim>::SetExtents(Extents<dim>{});
      ASSERT_GPU(GPU_FREE_HOST(data_));
   }


   void set(T* data, const Extents<dim>& ext) {
      IndexBase<T, dim>::SetExtents(ext);
      data_ = data;
   }


   template <typename... Ints>
   void set(T* data, Ints... ext) {
      set(data, Extents<dim>{ext...});
   }

   // Stage values supplied in a host type that differs from the tensor's
   // storage type.  In particular, the Fortran interface always owns double
   // precision buffers while a SINGLE_PREC build stores real values as float.
   template <typename U, typename... Ints>
   void set(U* source, Ints... ext) {
      static_assert(!std::is_same_v<T, U>, "Use the native set overload for matching types");
      // The Fortran bridge intentionally uses null pointers for optional
      // buffers (for example inactive phase-control and STT arrays).  In
      // fp64 those pointers can be retained without access; fp32 must retain
      // that contract rather than dereferencing one while staging a conversion.
      if(!source) {
         IndexBase<T, dim>::SetExtents(Extents<dim>{ext...});
         data_ = nullptr;
         return;
      }
      AllocateHost(Extents<dim>{ext...});
      std::transform(source, source + size(), data_,
                     [](U value) { return static_cast<T>(value); });
   }

   template <typename U>
   void copy_to(U* destination) const {
      std::transform(data_, data_ + size(), destination,
                     [](T value) { return static_cast<U>(value); });
   }


   T* data() {
      return size() == 0 ? nullptr : data_;
   }


   const T* data() const {
      return size() == 0 ? nullptr : data_;
   }


   bool empty() const {
      return !size();
   }


   ////////////////////////////////////////////////////////////////////////////////////////////////
   template <typename... Ints>
   T& operator()(Ints... indexes) {
      TENSOR_STATIC_ASSERT_DIMENSION();
      return data_[IndexBase<T, dim>::index_of(indexes...)];
   }


   template <typename... Ints>
   const T& operator()(Ints... indexes) const {
      TENSOR_STATIC_ASSERT_DIMENSION();
      return data_[IndexBase<T, dim>::index_of(indexes...)];
   }


   T& operator[](index_t i) {
      GPU_HOST_ASSERT(i > -1 && i < size());
      return data_[i];
   }


   const T& operator[](index_t i) const {
      GPU_HOST_ASSERT(i > -1 && i < size());
      return data_[i];
   }


   ////////////////////////////////////////////////////////////////////////////////////////////////
   void copy_sync(const Tensor& A) {
      assert(same_extents(*this, A));
      ASSERT_GPU(GPU_MEMCPY(data(), A.data(), size() * sizeof(T), GPU_MEMCPY_HOST_TO_HOST));
   }


   void copy_sync(const GpuTensor<T, dim>& A);

   template <typename U>
      requires (std::is_same_v<T, cpu_complex> && std::is_same_v<U, gpu_complex>)
   void copy_sync(const GpuTensor<U, dim>& A) {
      // The complex representations have equal size; memcpy permits the
      // less-aligned std::complex destination used by non-LUMI HIP builds.
      static_assert(sizeof(T) == sizeof(U),
                    "CPU and GPU complex values must have the same size for byte copy");
      static_assert(alignof(T) <= alignof(U),
                    "CPU complex values must not require stricter alignment than GPU values");
      assert(same_extents(*this, A));
      TensorDataMovementTracker::add_d2h(static_cast<size_t>(size()) * sizeof(U));
      ASSERT_GPU(GPU_MEMCPY(data(), A.data(), size() * sizeof(U), GPU_MEMCPY_DEVICE_TO_HOST));
   }


   // Tensor::copy_async(Tensor) is not supported since it is not an asynchronous operation
   void copy_async(const GpuTensor<T, dim>& A, GPU_STREAM_T stream = 0);


   void swap(Tensor<T, dim>& A) noexcept {
      std::swap(data_, A.data_);
      auto tmp_ext = this->extents();
      this->SetExtents(A.extents());
      A.SetExtents(tmp_ext);
   }


   T* begin() {
      return data();
   }


   const T* begin() const {
      return data();
   }


   T* end() {
      return data() + size();
   }


   const T* end() const {
      return data() + size();
   }


   const T* cbegin() const {
      return data();
   }


   const T* cend() const {
      return data() + size();
   }


   void transpose();


   void transposed_copy_to(GpuTensor<T, 2>& destination) const;

   // Upload a Fortran-layout exchange tensor [out, in, neighbour, site] as
   // [site, out, in, neighbour], making the site dimension contiguous on GPU.
   void tensor_exchange_copy_to(GpuTensor<T, 4>& destination) const;


   void zeros() {
      std::fill(begin(), end(), T{});
   }


   void resize(const Extents<dim>& ext_new, bool preserve = true) {
      if(preserve) {
         Extents<dim> ext_old = this->extents();
         Tensor<T, dim> old;
         this->swap(old);
         this->AllocateHost(ext_new);

         if constexpr(dim == 1) {
            this->copy_min_dim1(old);
         } else if constexpr(dim == 2) {
            this->copy_min_dim2(old);
         } else if constexpr(dim == 3) {
            this->copy_min_dim3(old);
         } else if constexpr(dim == 4) {
            this->copy_min_dim4(old);
         } else if constexpr(dim == 5) {
            this->copy_min_dim5(old);
         } else if constexpr(dim == 6) {
            this->copy_min_dim6(old);
         }

      } else {
         this->FreeHost();
         this->AllocateHost(ext_new);
      }
   }


private:
   void copy_min_dim1(const Tensor<T, dim>& A) {
      for(index_t i = 0; i < std::min(this->extent(0), A.extent(0)); ++i)
         (*this)(i) = A(i);
   }

   void copy_min_dim2(const Tensor<T, dim>& A) {
      for(index_t i = 0; i < std::min(this->extent(0), A.extent(0)); ++i)
         for(index_t j = 0; j < std::min(this->extent(1), A.extent(1)); ++j)
            (*this)(i, j) = A(i, j);
   }

   void copy_min_dim3(const Tensor<T, dim>& A) {
      for(index_t i = 0; i < std::min(this->extent(0), A.extent(0)); ++i)
         for(index_t j = 0; j < std::min(this->extent(1), A.extent(1)); ++j)
            for(index_t k = 0; k < std::min(this->extent(2), A.extent(2)); ++k)
               (*this)(i, j, k) = A(i, j, k);
   }

   void copy_min_dim4(const Tensor<T, dim>& A) {
      for(index_t i = 0; i < std::min(this->extent(0), A.extent(0)); ++i)
         for(index_t j = 0; j < std::min(this->extent(1), A.extent(1)); ++j)
            for(index_t k = 0; k < std::min(this->extent(2), A.extent(2)); ++k)
               for(index_t u = 0; u < std::min(this->extent(3), A.extent(3)); ++u)
                  (*this)(i, j, k, u) = A(i, j, k, u);
   }

   void copy_min_dim5(const Tensor<T, dim>& A) {
      for(index_t i = 0; i < std::min(this->extent(0), A.extent(0)); ++i)
         for(index_t j = 0; j < std::min(this->extent(1), A.extent(1)); ++j)
            for(index_t k = 0; k < std::min(this->extent(2), A.extent(2)); ++k)
               for(index_t u = 0; u < std::min(this->extent(3), A.extent(3)); ++u)
                  for(index_t w = 0; w < std::min(this->extent(4), A.extent(4)); ++w)
                     (*this)(i, j, k, u, w) = A(i, j, k, u, w);
   }

   void copy_min_dim6(const Tensor<T, dim>& A) {
      for(index_t i = 0; i < std::min(this->extent(0), A.extent(0)); ++i)
         for(index_t j = 0; j < std::min(this->extent(1), A.extent(1)); ++j)
            for(index_t k = 0; k < std::min(this->extent(2), A.extent(2)); ++k)
               for(index_t u = 0; u < std::min(this->extent(3), A.extent(3)); ++u)
                  for(index_t w = 0; w < std::min(this->extent(4), A.extent(4)); ++w)
                     for(index_t z = 0; z < std::min(this->extent(5), A.extent(5)); ++z)
                        (*this)(i, j, k, u, w, z) = A(i, j, k, u, w, z);
   }

   T* data_{};
};


template <typename T, index_t dim>
void Tensor<T, dim>::transpose() {
   // statically assert since partial template specialization is not allowed
   static_assert(dim == 2, "");

   std::unique_ptr<T[]> TR(new T[size()]);
   for(index_t i = 0; i < extent(0); ++i) {
      for(index_t j = 0; j < extent(1); ++j) {
         TR[i * extent(1) + j] = (*this)(i, j);
      }
   }

   this->SetExtents(extent(1), extent(0));
   std::copy(TR.get(), TR.get() + size(), data());
}


template <typename T>
std::ostream& operator<<(std::ostream& os, const Tensor<T, 1>& A) {
   os << std::fixed << std::setprecision(7);
   for(index_t i = 0; i < A.extent(0); ++i) {
      std::cout << A(i) << std::endl;
   }
   return os;
}


template <typename T>
std::ostream& operator<<(std::ostream& os, const Tensor<T, 2>& A) {
   os << std::fixed << std::setprecision(7);

   for(index_t i = 0; i < A.extent(0); ++i) {
      for(index_t j = 0; j < A.extent(1); ++j) {
         os << A(i, j) << " ";
      }
      os << std::endl;
   }
   return os;
}


template <typename T>
std::ostream& operator<<(std::ostream& os, const Tensor<T, 3>& A) {
   os << std::fixed << std::setprecision(7);

   for(index_t i = 0; i < A.extent(0); ++i) {
      os << "A(" << i << ", :, :) = " << std::endl;
      for(index_t j = 0; j < A.extent(1); ++j) {
         os << "  ";
         for(index_t k = 0; k < A.extent(2); ++k) {
            os << A(i, j, k) << " ";
         }
         os << std::endl;
      }
      os << std::endl;
   }
   return os;
}


template <typename T>
std::ostream& operator<<(std::ostream& os, const Tensor<T, 4>& A) {
   os << std::fixed << std::setprecision(7);

   for(index_t i = 0; i < A.extent(0); ++i) {
      for(index_t j = 0; j < A.extent(1); ++j) {
         os << "A(" << i << ", " << j << ", :, :) = " << std::endl;
         for(index_t k = 0; k < A.extent(2); ++k) {
            os << "  ";
            for(index_t l = 0; l < A.extent(3); ++l) {
               os << A(i, j, k, l) << " ";
            }
            os << std::endl;
         }
         os << std::endl;
      }
   }
   return os;
}


template <typename T, index_t dim>
class GpuTensor : private IndexBase<T, dim> {
public:
   using size_type = index_t;
   using value_type = T;

   using IndexBase<T, dim>::dimension;
   using IndexBase<T, dim>::size;
   using IndexBase<T, dim>::bytes;
   using IndexBase<T, dim>::extent;
   using IndexBase<T, dim>::extents;


   // can only be created on the host!
   __host__ GpuTensor() : IndexBase<T, dim>{}, data_{} {
   }


   // shallow copy of data
   GpuTensor(const GpuTensor&) = default;
   GpuTensor& operator=(const GpuTensor&) = default;


   // for example if t is Tensor and ct is GpuTensor, can be used as follows:
   // ct.Allocate(t.extents());
   __host__ void Allocate(const Extents<dim>& ext) {
      IndexBase<T, dim>::SetExtents(ext);
      ASSERT_GPU(GPU_MALLOC(&data_, size() * sizeof(T)));
      std::ostringstream shape;
      for(index_t d = 0; d < dim; ++d) shape << (d == 0 ? "" : "x") << extent(d);
      TensorMemoryTracker::add_device_tensor(data_, static_cast<int64_t>(size() * sizeof(T)),
                                             typeid(T).name(), shape.str());
   }


   template <typename... Ints>
   __host__ void Allocate(Ints... ext) {
      Allocate(Extents<dim>{ext...});
   }


   __host__ void Free() {
      TensorMemoryTracker::remove_device_tensor(data_, static_cast<int64_t>(size() * sizeof(T)));
      IndexBase<T, dim>::SetExtents(Extents<dim>{});
      ASSERT_GPU(GPU_FREE(data_));
   }


   __host__ __device__ T* data() {
      return size() == 0 ? nullptr : data_;
   }


   __host__ __device__ const T* data() const {
      return size() == 0 ? nullptr : data_;
   }


   __host__ __device__ bool empty() const {
      return !size();
   }


   ////////////////////////////////////////////////////////////////////////////////////////////////
   template <typename... Ints>
   __device__ T& operator()(Ints... indexes) {
      TENSOR_STATIC_ASSERT_DIMENSION();
      return data_[IndexBase<T, dim>::index_of(indexes...)];
   }


   template <typename... Ints>
   __device__ const T& operator()(Ints... indexes) const {
      TENSOR_STATIC_ASSERT_DIMENSION();
      return data_[IndexBase<T, dim>::index_of(indexes...)];
   }


   __device__ T& operator[](index_t i) {
      GPU_HOST_ASSERT(i > -1 && i < size());
      return data_[i];
   }


   __device__ const T& operator[](index_t i) const {
      GPU_HOST_ASSERT(i > -1 && i < size());
      return data_[i];
   }


   ////////////////////////////////////////////////////////////////////////////////////////////////
   __host__ void copy_sync(const Tensor<T, dim>& A) {
      assert(same_extents(*this, A));
      TensorDataMovementTracker::add_h2d(static_cast<size_t>(size()) * sizeof(T));
      ASSERT_GPU(GPU_MEMCPY(data(), A.data(), size() * sizeof(T), GPU_MEMCPY_HOST_TO_DEVICE));
   }


   __host__ void copy_sync(const GpuTensor<T, dim>& A) {
      assert(same_extents(*this, A));
      ASSERT_GPU(GPU_MEMCPY(data(), A.data(), size() * sizeof(T), GPU_MEMCPY_DEVICE_TO_DEVICE));
   }


   __host__ void copy_async(const Tensor<T, dim>& A, GPU_STREAM_T stream = 0) {
      assert(same_extents(*this, A));
       TensorDataMovementTracker::add_h2d_async(static_cast<size_t>(size()) * sizeof(T));
      ASSERT_GPU(GPU_MEMCPY_ASYNC(
          data(), A.data(), size() * sizeof(T), GPU_MEMCPY_HOST_TO_DEVICE, stream));
   }


   __host__ void copy_async(const GpuTensor<T, dim>& A, GPU_STREAM_T stream = 0) {
      assert(same_extents(*this, A));
      ASSERT_GPU(GPU_MEMCPY_ASYNC(
          data(), A.data(), size() * sizeof(T), GPU_MEMCPY_DEVICE_TO_DEVICE, stream));
   }


   __host__ void swap(GpuTensor<T, dim>& A) noexcept {
      std::swap(data_, A.data_);
      auto tmp_ext = this->extents();
      this->SetExtents(A.extents());
      A.SetExtents(tmp_ext);
   }


   void zeros() {
      ASSERT_GPU(GPU_MEMSET(data(), 0, size() * sizeof(T)));
   }

   void zeros_async(GPU_STREAM_T stream = 0) {
      ASSERT_GPU(GPU_MEMSET_ASYNC(data(), 0, size() * sizeof(T), stream));
   }


private:
   T* data_{};
};


template <typename T, index_t dim>
void Tensor<T, dim>::copy_sync(const GpuTensor<T, dim>& A) {
   assert(same_extents(*this, A));
   TensorDataMovementTracker::add_d2h(static_cast<size_t>(size()) * sizeof(T));
   ASSERT_GPU(GPU_MEMCPY(data(), A.data(), size() * sizeof(T), GPU_MEMCPY_DEVICE_TO_HOST));
}


template <typename T, index_t dim>
void Tensor<T, dim>::copy_async(const GpuTensor<T, dim>& A, GPU_STREAM_T stream) {
   assert(same_extents(*this, A));
   TensorDataMovementTracker::add_d2h_async(static_cast<size_t>(size()) * sizeof(T));
   ASSERT_GPU(
      GPU_MEMCPY_ASYNC(data(), A.data(), size() * sizeof(T), GPU_MEMCPY_DEVICE_TO_HOST, stream));
}


template <typename T, index_t dim>
void Tensor<T, dim>::transposed_copy_to(GpuTensor<T, 2>& destination) const {
   static_assert(dim == 2, "transposed_copy_to is only valid for rank-2 tensors");
   assert(destination.extent(0) == extent(1));
   assert(destination.extent(1) == extent(0));

   std::vector<T> transposed(static_cast<size_t>(size()));
   for(index_t i = 0; i < extent(0); ++i) {
      for(index_t j = 0; j < extent(1); ++j) {
         transposed[static_cast<size_t>(j + i * destination.extent(0))] = (*this)(i, j);
      }
   }

   Tensor<T, 2> staging(transposed.data(), destination.extents());
   destination.copy_sync(staging);
}


template <typename T, index_t dim>
void Tensor<T, dim>::tensor_exchange_copy_to(GpuTensor<T, 4>& destination) const {
   static_assert(dim == 4, "tensor_exchange_copy_to is only valid for rank-4 tensors");
   assert(destination.extent(0) == extent(3));
   assert(destination.extent(1) == extent(0));
   assert(destination.extent(2) == extent(1));
   assert(destination.extent(3) == extent(2));

   std::vector<T> reordered(static_cast<size_t>(size()));
   const index_t sites = extent(3);
   for(index_t site = 0; site < sites; ++site) {
      for(index_t neighbour = 0; neighbour < extent(2); ++neighbour) {
         for(index_t in = 0; in < extent(1); ++in) {
            for(index_t out = 0; out < extent(0); ++out) {
               const index_t source = out + extent(0) *
                   (in + extent(1) * (neighbour + extent(2) * site));
               const index_t destination_index = site + sites *
                   (out + extent(0) * (in + extent(1) * neighbour));
               reordered[static_cast<size_t>(destination_index)] = data_[source];
            }
         }
      }
   }

   Tensor<T, 4> staging(reordered.data(), destination.extents());
   destination.copy_sync(staging);
}
