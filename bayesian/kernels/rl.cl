// GenBayesUnfold : the Richardson-Lucy iteration in OpenCL 1.2 (float)
// R is stored state by state : a chunk holds states j0 .. j0 + nj - 1, row j (bins 0 .. n - 1) at R[j * n]
// first / last : the bins where a state is not 0 ; s : the sum of each state's response

// f = background
__kernel void fold_init(__global float* f, __global const float* b, const int n) {
	const int i = get_global_id(0);
	if (i < n) {
		f[i] = b[i];
	}
}

// f += R w for the states of one chunk : one work-item per bin, the states in order (the reads of a group are in order)
__kernel void fold_chunk(__global const float* R, __global const float* w, __global const int* first, __global const int* last, const int j0, const int nj, const int n, __global float* f) {
	const int i = get_global_id(0);
	if (i >= n) {
		return;
	}
	float acc = f[i];
	for (int j = 0; j < nj; ++j) {
		const int g = j0 + j;
		if (i >= first[g] && i < last[g]) {
			acc += R[(ulong)j * (ulong)n + (ulong)i] * w[g];
		}
	}
	f[i] = acc;
}

// q = d / f (0 where f is 0) and the chi2 of f, (d - f)^2 / f : each work-item a compensated (Kahan) sum over its bins,
// then a sum over the group into partial[group] (the host adds the groups in double)
__kernel void ratio_chi2(__global const float* d, __global const float* f, __global float* q, const int n, __global float* partial, __local float* scratch) {
	float sum = 0.0f, comp = 0.0f;
	for (int i = get_global_id(0); i < n; i += get_global_size(0)) {
		const float fi = f[i];
		float qi = 0.0f;
		if (fi > 0.0f) {
			const float di = d[i];
			qi = di / fi;
			const float r = di - fi;
			const float y = r * r / fi - comp;
			const float t = sum + y;
			comp = (t - sum) - y;
			sum = t;
		}
		q[i] = qi;
	}
	const int l = get_local_id(0);
	scratch[l] = sum;
	barrier(CLK_LOCAL_MEM_FENCE);
	for (int s = get_local_size(0) / 2; s > 0; s >>= 1) {
		if (l < s) {
			scratch[l] += scratch[l + s];
		}
		barrier(CLK_LOCAL_MEM_FENCE);
	}
	if (l == 0) {
		partial[get_group_id(0)] = scratch[0];
	}
}

// w_j *= sum_i R_ij q_i / s_j for the states of one chunk : one work-group per state ; with a gaussian prior (iv_j =
// 1 / sigma^2 > 0, mean mu_j) the maximum of the EM step's posterior instead (UpdateWeight in Backend.hpp)
__kernel void back_chunk(__global const float* R, __global const float* q, __global const int* first, __global const int* last, __global const float* s, const int j0, const int n, __global float* w, __local float* scratch, __global const float* mu, __global const float* iv) {
	const int j = get_group_id(0);
	const int g = j0 + j;
	const int l = get_local_id(0);
	__global const float* row = R + (ulong)j * (ulong)n;
	float sum = 0.0f;
	for (int i = first[g] + l; i < last[g]; i += get_local_size(0)) {
		sum += row[i] * q[i];
	}
	scratch[l] = sum;
	barrier(CLK_LOCAL_MEM_FENCE);
	for (int t = get_local_size(0) / 2; t > 0; t >>= 1) {
		if (l < t) {
			scratch[l] += scratch[l + t];
		}
		barrier(CLK_LOCAL_MEM_FENCE);
	}
	if (l == 0) {
		const float a = scratch[0], sj = s[g], ivj = iv[g];
		if (ivj > 0.0f) {
			const float z = w[g] * a, c = sj - mu[g] * ivj, disc = sqrt(c * c + 4.0f * z * ivj);
			w[g] = c >= 0.0f ? (disc + c > 0.0f ? 2.0f * z / (c + disc) : 0.0f) : (disc - c) / (2.0f * ivj);
		} else if (sj > 0.0f) {
			w[g] *= a / sj;
		}
	}
}
