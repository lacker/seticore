#include <assert.h>
#include <cuda.h>
#include <iostream>

#include "cuda_util.h"
#include "taylor.h"
#include "util.h"

using namespace std;

/*
  Apologies for the length of this comment, but the Taylor tree algorithm is
  fairly complicated for the number of lines of code it is, so it takes
  a while to explain. My hope is that this code will be comprehensible
  for people that have not seen the Taylor tree algorithm before.

  These paths are diagonal paths through the data, touching one element
  per row, using the nearest cell to a straight line. For example, if
  num_timesteps is 4, the paths for each path_offset look like:

  path_offset:   0        1         2          3
                 ..X..    ..X...    ..X....    ..X.....
                 ..X..    ..X...    ...X...    ...X....
                 ..X..    ...X..    ...X...    ....X...
                 ..X..    ...X..    ....X..    .....X..

  At a high level, you can recursively calculate all the sums of these
  paths in O(n log n) operations by running on the top half, then the
  bottom half, then adding them up appropriately.

  The key to understanding this code is to understand the format of
  the buffers: source_buffer and target_buffer.
  source_buffer and target_buffer store the sum along an
  approximately-linear path through the input data. The best way to
  think of them is as three-dimensional arrays, indexed like

  buffer[time_block][path_offset][start_frequency]

  path_offset is the difference between the frequency of the starting
  point of the path and the ending point of the path. It's in the range:
  [0, path_length)

  start_frequency is the index of the starting frequency, in the range:
  [0, num_freqs)

  time_block is a bit weirder. In our recursion, we don't need to keep
  sums for every possible start time. We can cut the number of start
  times in half, every step through the recursion. After n steps of
  recursion, we only need to keep a sum for every 2^n timesteps. So if
  start_time is the index of the starting time, in [0, num_timesteps),
  time_block obeys the relation

  time_block * path_length = start_time

  time_block thus is in the range:
  [0, num_timesteps / path_length)

  and each time block represents data for sums over path_length
  different start times.

  So each buffer holds (num_timesteps * num_freqs) elements.

  When we read input data, it's normally thought of as a two-dimensional
  array, indexed like

  input[time][frequency]

  Since we just pass the buffers around as one-dimensional arrays, this
  is essentially equivalent to thinking of it as a three-dimensional
  array in the above format, with path_offset always equal to zero.

  When we finish running the Taylor tree algorithm, time_block will
  always be zero. Thus we can think of the final output as a
  two-dimensional array as well, indexed like

  output[path_offset][start_frequency]

  It's really just for understanding the intervening steps that it's
  better to think of these buffers as being three-dimensional arrays.

  There's one more detail: drift blocks. So far we've explained the case
  where drift_block = 0, and we are calculating slopes between vertical
  and one horizontal-step-per-vertical step. You can think of this as
  the drift range [0, 1] when measured in units of
  horizontal-step-per-vertical-step. We can use a similar algorithm to
  calculate sums for all slopes in [drift_block, drift_block+1], if we just shift all
  accesses of the kth timestep by an extra drift_block * k.
*/

/*
  Kernel to run one round of the Taylor tree algorithm on an input array.

  We assume that the caller is using a grid tiling such that
  blockIdx.x * blockDim.x + threadIdx.x
  will cover all frequencies.
*/
__global__ void oneStepTaylorKernel(const float* source_buffer, float* target_buffer,
                                    int num_timesteps, int num_freqs, int path_length,
                                    int drift_block) {
  assert(path_length <= num_timesteps);
  int freq = blockIdx.x * blockDim.x + threadIdx.x;
  if (freq < 0 || freq >= num_freqs) {
    return;
  }

  taylorOneStepOneChannel(source_buffer, target_buffer,
                          freq, num_timesteps, num_freqs, num_freqs, path_length,
                          drift_block);
}

/*
  Run all rounds of the Taylor tree algorithm.
  buffer1 and buffer2 are two GPU buffers provided to do work.
  Returns the buffer that the eventual output is in.
 */
const float* basicTaylorTree(const float* input, float* buffer1, float* buffer2,
                             int num_timesteps, int num_channels, int drift_block) {
  // This will create one cuda thread per frequency bin
  int grid_size = (num_channels + CUDA_MAX_THREADS - 1) / CUDA_MAX_THREADS;

  // The dataflow among the buffers looks like:
  // input -> buffer1 -> buffer2 -> buffer1 -> buffer2 -> ...
  // We use the aliases source_buffer and target_buffer to make this simpler.
  // In each pass through the upcoming loop, we are reading from
  // source_buffer and writing to target_buffer.
  const float* source_buffer = input;
  float* target_buffer = buffer1;

  // Each pass through the data calculates the sum of paths that are
  // twice as long as the previous path, until we reach our goal,
  // which is paths of length num_timesteps.
  for (int path_length = 2; path_length <= num_timesteps; path_length *= 2) {

    // Invoke cuda kernel
    oneStepTaylorKernel<<<grid_size, CUDA_MAX_THREADS>>>
      (source_buffer, target_buffer, num_timesteps, num_channels,
       path_length, drift_block);
    checkCuda("taylorTreeOneStepKernel");

    // Swap buffer aliases to make the old target the new source
    if (target_buffer == buffer1) {
      source_buffer = buffer1;
      target_buffer = buffer2;
    } else if (target_buffer == buffer2) {
      source_buffer = buffer2;
      target_buffer = buffer1;
    } else {
      cerr << "programmer error; control flow should not reach here\n";
      exit(2);
    }
  }

  // The final path sums are in source_buffer because we did one last
  // alias-swap
  return source_buffer;
}

/*
  The tiled version of the Taylor tree algorithm first maps data into shared memory,
  and then runs the Taylor tree algorithm within shared memory.

  This shared memory is statically allocated, so we need to determine its size at
  runtime, which these helper functions handle.

  tileWidth determines the number of channels we can allocate in shared memory, given
  the number of timesteps. We use two grids of floats, so a grid size of 4096 entries
  equals 32k of shared memory, which is a reasonable size to target
  for modern GPUs (as of mid-2022).
*/
__host__ __device__ constexpr int tileWidth(int num_timesteps) {
  int total = 4096;
  int answer = total / num_timesteps;
  assert(answer * num_timesteps == total);
  
  // Width needs to be greater than timesteps, or the tiled algorithm
  // cannot work
  assert(answer > num_timesteps);

  return answer;
}

/*
  tileBlockWidth returns the size of the tile which will actually be
  able to generate correct results. Beyond this point, the algorithm
  will "run off the edge" of the tile when trying to add path sums.
 */
__host__ __device__ constexpr int tileBlockWidth(int num_timesteps) {
  return tileWidth(num_timesteps) - num_timesteps;
}

// For a search, keep just the winning path while doing the last Taylor
// addition. Each thread owns one output channel across this drift block.
// The full tree is still available for incoherent power and other callers.
__device__ __forceinline__ void selectTopPath(
    const float* source, int length, int stride, int chan, int freq,
    int num_channels, int drift, int shift, float* sums, int* blocks, int* offsets) {
  const int first_end = freq + (length - 1) * drift;
  // Preserve the original search's early exit at the first invalid endpoint.
  if (first_end < 0 || first_end >= num_channels) return;

  float best = sums[freq];
  int winner = -1;
  // Same additions as taylorOneStepOneChannel. For shared tiles unmapDrift
  // already applied the shift. Strict comparison keeps the first winner on ties.
  for (int offset = 0; offset < length; ++offset) {
    if (first_end + offset >= num_channels) break;
    int half = offset / 2;
    int second = chan + shift + (offset + 1) / 2;
    float value = source[half * stride + chan] +
                  source[(half + length / 2) * stride + second];
    if (value > best) {
      best = value;
      winner = offset;
    }
  }
  if (winner >= 0) {
    sums[freq] = best;
    blocks[freq] = drift;
    offsets[freq] = winner;
  }
}

__global__ void finishTaylorSearch(const float* halves, int length,
                                    int num_channels, int drift, float* sums,
                                    int* blocks, int* offsets) {
  int freq = blockIdx.x * blockDim.x + threadIdx.x;
  if (freq >= num_channels) return;
  selectTopPath(halves, length, num_channels, freq, freq, num_channels, drift,
                drift * (length / 2), sums, blocks, offsets);
}

/*
  Only the non-overlapping part of a tile writes results. The remaining
  columns supply neighboring channels for the recursive additions.
 */
#define TILED_OUTPUT(buffer, n) \
  if (num_timesteps == n) { \
    if (chan >= tile_block_width || chan + block_start >= num_channels) return; \
    if (select_top) { \
      selectTopPath(buffer, n, tile_width, chan, chan + block_start, \
                    num_channels, drift, 0, output, blocks, offsets); \
    } else { \
      taylorOneStepOneChannel(buffer, output_start, chan, num_timesteps, \
                              tile_width, num_channels, n, 0); \
    } \
    return; \
  }

/*
 tiledTaylorKernel maps a tile of the input data into shared memory and runs
 the Taylor tree algorithm within shared memory.

 num_timesteps is the size of each tile, rather than the size of the
 input data.

 blockIdx.x is the horizontal index of the block.
 So each block starts at channel blockIdx.x * tile_block_width.
 threadIdx.x is the channel that this thread handles within the block.
 blockIdx.y is the vertical index of the block. This can only be
 greater than zero when the input data is larger than num_timesteps.

 In testing, unrolling this loop really did help, about 20% speedup.
*/
template<int num_timesteps, bool select_top = false>
__global__ void tiledTaylorKernel(const float* input, float* output,
                                  int num_channels, int drift,
                                  int* blocks = nullptr, int* offsets = nullptr) {
  const int tile_width = tileWidth(num_timesteps);
  const int tile_block_width = tileBlockWidth(num_timesteps);
  __shared__ float buffer1[num_timesteps * tile_width];
  __shared__ float buffer2[num_timesteps * tile_width];
  int block_start = blockIdx.x * tile_block_width;
  int time_offset = blockIdx.y * num_timesteps;
  int chan = threadIdx.x;
  float* output_start = output + block_start + time_offset * num_channels;

  unmapDrift(input, buffer1, num_timesteps, time_offset, chan, block_start,
             num_channels, tile_width, drift); 
  __syncthreads();
  
  taylorOneStepOneChannel(buffer1, buffer2, chan, num_timesteps,
                          tile_width, tile_width, 2, 0);
  __syncthreads();
  
  TILED_OUTPUT(buffer2, 4);
  taylorOneStepOneChannel(buffer2, buffer1, chan, num_timesteps,
                          tile_width, tile_width, 4, 0);
  __syncthreads();
  
  TILED_OUTPUT(buffer1, 8);
  taylorOneStepOneChannel(buffer1, buffer2, chan, num_timesteps,
                          tile_width, tile_width, 8, 0);  
  __syncthreads();
  
  TILED_OUTPUT(buffer2, 16);
  taylorOneStepOneChannel(buffer2, buffer1, chan, num_timesteps,
                          tile_width, tile_width, 16, 0);
  __syncthreads();

  TILED_OUTPUT(buffer1, 32);
}

/*
  Run the tiled taylor tree algorithm.
  Valid num_timesteps are listed explicitly to ensure that nvcc
  compiles the kernel for all possible templates.
 */
template<bool select_top>
static void runTiledTaylor(const float* input, float* output, int num_timesteps,
                           int num_channels, int drift_block,
                           int* blocks, int* offsets) {
  int tile_width = tileWidth(num_timesteps);
  int tile_block_width = tileBlockWidth(num_timesteps);
  int num_blocks = (num_channels + tile_block_width - 1) / tile_block_width;
  
  switch(num_timesteps) {
  case 4:
    tiledTaylorKernel<4, select_top><<<num_blocks, tile_width>>>
      (input, output, num_channels, drift_block, blocks, offsets);
    break;
  case 8:
    tiledTaylorKernel<8, select_top><<<num_blocks, tile_width>>>
      (input, output, num_channels, drift_block, blocks, offsets);
    break;
  case 16:
    tiledTaylorKernel<16, select_top><<<num_blocks, tile_width>>>
      (input, output, num_channels, drift_block, blocks, offsets);
    break;
  case 32:
    tiledTaylorKernel<32, select_top><<<num_blocks, tile_width>>>
      (input, output, num_channels, drift_block, blocks, offsets);
    break;
  default:
    cerr << "cannot run tiledTaylorTree on num_timesteps = " << num_timesteps << endl;
    exit(2);
  }
  
  checkCuda("tiledTaylorTree");
}

void tiledTaylorTree(const float* input, float* output, int num_timesteps,
                     int num_channels, int drift_block) {
  runTiledTaylor<false>(input, output, num_timesteps, num_channels, drift_block,
                        nullptr, nullptr);
}

/*
  Run the tiles, then advance up to final_length. Search stops one round
  early so that the last additions can feed peak selection directly.

  TODO: we could do some sort of tiling for the subsequent stage as well.
 */
static float* partialTaylorTree(const float* input, float* buffer1, float* buffer2,
                                int num_timesteps, int num_channels, int drift_block,
                                int final_length) {
  assert(num_timesteps >= 64);
  assert(isPowerOfTwo(num_timesteps));

  // First pass: do tiles of height 32
  int tile_width = tileWidth(32);
  int tile_block_width = tileBlockWidth(32);
  int num_blocks = (num_channels + tile_block_width - 1) / tile_block_width;
  dim3 grid_dim(num_blocks, num_timesteps / 32, 1);
  dim3 block_dim(tile_width, 1, 1);
  tiledTaylorKernel<32><<<grid_dim, block_dim>>>
    (input, buffer1, num_channels, drift_block);

  checkCuda("first stage: tiledTaylorKernel");

  float* source = buffer1;
  float* target = buffer2;  
  int grid_size = (num_channels + CUDA_MAX_THREADS - 1) / CUDA_MAX_THREADS;

  for (int path_length = 64; path_length <= final_length; path_length *= 2) {
    oneStepTaylorKernel<<<grid_size, CUDA_MAX_THREADS>>>
      (source, target, num_timesteps, num_channels, path_length, drift_block); 
    checkCuda("second stage: oneStepTaylorKernel");

    swap(source, target);
  }
  
  return source;
}

const float* twoStageTaylorTree(const float* input, float* buffer1, float* buffer2,
                                int num_timesteps, int num_channels, int drift_block) {
  return partialTaylorTree(input, buffer1, buffer2, num_timesteps, num_channels,
                           drift_block, num_timesteps);
}

void searchTaylorTree(const float* input, float* buffer1, float* buffer2,
                      int num_timesteps, int num_channels, int drift_block,
                      float* sums, int* blocks, int* offsets) {
  if (num_timesteps >= 4 && num_timesteps <= 32) {
    runTiledTaylor<true>(input, sums, num_timesteps, num_channels, drift_block,
                         blocks, offsets);
    return;
  }
  // With two timesteps the input rows are already the two half trees.
  const float* halves = input;
  if (num_timesteps > 2) {
    halves = partialTaylorTree(input, buffer1, buffer2, num_timesteps,
                               num_channels, drift_block, num_timesteps / 2);
  }
  const int threads = 256;
  int grid = (num_channels + threads - 1) / threads;
  finishTaylorSearch<<<grid, threads>>>(halves, num_timesteps, num_channels,
                                        drift_block, sums, blocks, offsets);
  checkCuda("finishTaylorSearch");
}

/*
  Run a Taylor tree algorithm on the data in source_buffer, picking
  the best algorithm according to the data size.
 */
const float* optimizedTaylorTree(const float* source, float* buffer1, float* buffer2,
                                 int num_timesteps, int num_channels, int drift_block) {
  if (num_timesteps == 2) {
    // Only basic bothers to handle the n=2 case
    return basicTaylorTree(source, buffer1, buffer2, num_timesteps, num_channels,
                           drift_block);
  }

  if (num_timesteps <= 32) {
    // We can do it in one step of tiled
    tiledTaylorTree(source, buffer1, num_timesteps, num_channels, drift_block);
    return buffer1;
  }

  // Use two-stage for large inputs
  return twoStageTaylorTree(source, buffer1, buffer2, num_timesteps, num_channels,
                            drift_block);
}
