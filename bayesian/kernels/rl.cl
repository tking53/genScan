// GenBayesUnfold : the Richardson-Lucy iteration in OpenCL 1.2 (float)
// R is stored state by state : a chunk holds states j0 .. j0 + nj - 1, row j (bins 0 .. n - 1) at R[j * n]
// first / last : the bins where a state is not 0 ; s : the sum of each state's response
// built with -DPIECE=P : R sparse by pieces of P bins, a chunk's stored pieces one after another in R and tab[jl *
// pieces + i / P] where the piece of bin i of the chunk's state jl starts (-1 : not stored, all 0) ; RV reads a value
// either way, RSTORED says whether the piece of a bin is stored

#ifdef PIECE
#define RTAB , __global const int* tab
#define RPIECES(n) (((n) + PIECE - 1) / PIECE)
#define RSTORED(jl, i) (tab[(ulong)(jl) * (ulong)RPIECES(n) + (ulong)((i) / PIECE)] >= 0)
float rpiece(__global const float* R, __global const int* tab, const int jl, const int i, const int n) {
	const int o = tab[(ulong)jl * (ulong)RPIECES(n) + (ulong)(i / PIECE)];
	return o < 0 ? 0.0f : R[(ulong)o + (ulong)(i % PIECE)];
}
#define RV(jl, i) rpiece(R, tab, (jl), (i), n)
#else
#define RTAB
#define RSTORED(jl, i) 1
#define RV(jl, i) R[(ulong)(jl) * (ulong)n + (ulong)(i)]
#endif

// f = background
__kernel void fold_init(__global float* f, __global const float* b, const int n) {
	const int i = get_global_id(0);
	if (i < n) {
		f[i] = b[i];
	}
}

// f += R w for the states of one chunk : one work-item per bin, the states in order (the reads of a group are in order)
__kernel void fold_chunk(__global const float* R, __global const float* w, __global const int* first, __global const int* last, const int j0, const int nj, const int n, __global float* f RTAB) {
	const int i = get_global_id(0);
	if (i >= n) {
		return;
	}
	float acc = f[i];
	for (int j = 0; j < nj; ++j) {
		const int g = j0 + j;
		if (i >= first[g] && i < last[g]) {
			acc += RV(j, i) * w[g];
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
__kernel void back_chunk(__global const float* R, __global const float* q, __global const int* first, __global const int* last, __global const float* s, const int j0, const int n, __global float* w, __local float* scratch, __global const float* mu, __global const float* iv RTAB) {
	const int j = get_group_id(0);
	const int g = j0 + j;
	const int l = get_local_id(0);
	float sum = 0.0f;
	for (int i = first[g] + l; i < last[g]; i += get_local_size(0)) {
		sum += RV(j, i) * q[i];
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

#ifdef KB
// ---- batched replicas : KB fits at once, each read of R used by all of them (built with -DKB=K) ----
// the data, fold, ratio and fixed background are bin-major, the replica fastest : x[i * KB + k] ; the weights
// state-major : w[j * KB + k] ; the free background scales (after the response functions, mresp on) have their rows
// per replica : srows[(q * n + i) * KB + k], their sums ssum[q * KB + k]

float update_weight(const float w, const float a, const float s, const float mu, const float iv) {
	if (iv > 0.0f) {
		const float z = w * a, c = s - mu * iv, disc = sqrt(c * c + 4.0f * z * iv);
		return c >= 0.0f ? (disc + c > 0.0f ? 2.0f * z / (c + disc) : 0.0f) : (disc - c) / (2.0f * iv);
	}
	return s > 0.0f ? w * a / s : w;
}

__kernel void fold_init_batch(__global float* f, __global const float* b, const int nk) {
	const int t = get_global_id(0);
	if (t < nk) {
		f[t] = b[t];
	}
}

// f[i, k] += sum_j R_ij w[j, k] over the response functions of a chunk : one work-item per bin, R read once for KB
// fits ; the weights and spans of TS states at a time loaded once per work-group into local memory
#define TS 64
__kernel void fold_batch(__global const float* R, __global const float* w, __global const int* first, __global const int* last, const int j0, const int nj, const int n, const int mresp, __global float* f, __local float* wl, __local int* fl RTAB) {
	const int i = get_global_id(0), l = get_local_id(0), size = get_local_size(0);
	float acc[KB];
	for (int k = 0; k < KB; ++k) {
		acc[k] = i < n ? f[(ulong)i * KB + k] : 0.0f;
	}
	const int stop = min(nj, mresp - j0);
	for (int t0 = 0; t0 < stop; t0 += TS) {
		const int ts = min(TS, stop - t0);
		for (int x = l; x < ts * KB; x += size) {
			wl[x] = w[(ulong)(j0 + t0) * KB + x];
		}
		for (int x = l; x < ts; x += size) {
			fl[2 * x] = first[j0 + t0 + x];
			fl[2 * x + 1] = last[j0 + t0 + x];
		}
		barrier(CLK_LOCAL_MEM_FENCE);
		if (i < n) {
			for (int jj = 0; jj < ts; ++jj) {
				if (i >= fl[2 * jj] && i < fl[2 * jj + 1]) {
					const float r = RV(t0 + jj, i);
					if (r != 0.0f) {
						for (int k = 0; k < KB; ++k) {
							acc[k] += r * wl[jj * KB + k];
						}
					}
				}
			}
		}
		barrier(CLK_LOCAL_MEM_FENCE);
	}
	if (i < n) {
		for (int k = 0; k < KB; ++k) {
			f[(ulong)i * KB + k] = acc[k];
		}
	}
}

// f[i, k] += sum_q scale[q, k] srows[q, i, k] : one work-item per (bin, replica)
__kernel void fold_scales_batch(__global const float* srows, __global const float* w, const int nq, const int mresp, const int n, __global float* f) {
	const int t = get_global_id(0);
	if (t >= n * KB) {
		return;
	}
	const int i = t / KB, k = t % KB;
	float acc = f[t];
	for (int q = 0; q < nq; ++q) {
		acc += w[(ulong)(mresp + q) * KB + k] * srows[((ulong)q * (ulong)n + (ulong)i) * KB + k];
	}
	f[t] = acc;
}

// q = d / f and the chi2 of each replica : compensated sums per work-item, reduced per replica into partial[group, k]
__kernel void ratio_chi2_batch(__global const float* d, __global const float* f, __global float* q, const int n, __global float* partial, __local float* scratch) {
	float sum[KB], comp[KB];
	for (int k = 0; k < KB; ++k) {
		sum[k] = 0.0f;
		comp[k] = 0.0f;
	}
	for (int i = get_global_id(0); i < n; i += get_global_size(0)) {
		for (int k = 0; k < KB; ++k) {
			const ulong at = (ulong)i * KB + k;
			const float fi = f[at];
			float qi = 0.0f;
			if (fi > 0.0f) {
				const float di = d[at];
				qi = di / fi;
				const float r = di - fi;
				const float y = r * r / fi - comp[k];
				const float t = sum[k] + y;
				comp[k] = (t - sum[k]) - y;
				sum[k] = t;
			}
			q[at] = qi;
		}
	}
	const int l = get_local_id(0);
	for (int k = 0; k < KB; ++k) {
		scratch[l] = sum[k];
		barrier(CLK_LOCAL_MEM_FENCE);
		for (int s = get_local_size(0) / 2; s > 0; s >>= 1) {
			if (l < s) {
				scratch[l] += scratch[l + s];
			}
			barrier(CLK_LOCAL_MEM_FENCE);
		}
		if (l == 0) {
			partial[get_group_id(0) * KB + k] = scratch[0];
		}
		barrier(CLK_LOCAL_MEM_FENCE);
	}
}

// the update of the response functions of a chunk : one work-group per state, R read once for KB fits ; a replica
// with active 0 has stopped and keeps its weights
__kernel void back_batch(__global const float* R, __global const float* q, __global const int* first, __global const int* last, __global const float* s, const int j0, const int n, const int mresp, __global float* w, __local float* scratch, __global const float* mu, __global const float* iv, __global const int* active RTAB) {
	const int g = j0 + get_group_id(0);
	if (g >= mresp) {
		return;
	}
	const int l = get_local_id(0);
	const int jl = get_group_id(0);
	float sums[KB];
	for (int k = 0; k < KB; ++k) {
		sums[k] = 0.0f;
	}
	for (int i = first[g] + l; i < last[g]; i += get_local_size(0)) {
		const float r = RV(jl, i);
		if (r != 0.0f) {
			__global const float* qi = q + (ulong)i * KB;
			for (int k = 0; k < KB; ++k) {
				sums[k] += r * qi[k];
			}
		}
	}
	// the KB sums of every work-item reduced together : scratch holds local size x KB
	for (int k = 0; k < KB; ++k) {
		scratch[l * KB + k] = sums[k];
	}
	barrier(CLK_LOCAL_MEM_FENCE);
	for (int t = get_local_size(0) / 2; t > 0; t >>= 1) {
		if (l < t) {
			for (int k = 0; k < KB; ++k) {
				scratch[l * KB + k] += scratch[(l + t) * KB + k];
			}
		}
		barrier(CLK_LOCAL_MEM_FENCE);
	}
	if (l < KB && active[l] != 0) {
		const ulong at = (ulong)g * KB + l;
		w[at] = update_weight(w[at], scratch[l], s[g], mu[g], iv[g]);
	}
}

// the update of the free background scales : one work-group per (scale, replica)
__kernel void back_scales_batch(__global const float* srows, __global const float* q, __global const float* ssum, const int nq, const int mresp, const int n, __global float* w, __global const float* mu, __global const float* iv, __global const int* active, __local float* scratch) {
	const int t = get_group_id(0);
	const int qs = t / KB, k = t % KB;
	const int l = get_local_id(0);
	float sum = 0.0f;
	for (int i = l; i < n; i += get_local_size(0)) {
		sum += srows[((ulong)qs * (ulong)n + (ulong)i) * KB + k] * q[(ulong)i * KB + k];
	}
	scratch[l] = sum;
	barrier(CLK_LOCAL_MEM_FENCE);
	for (int s = get_local_size(0) / 2; s > 0; s >>= 1) {
		if (l < s) {
			scratch[l] += scratch[l + s];
		}
		barrier(CLK_LOCAL_MEM_FENCE);
	}
	if (l == 0 && active[k] != 0) {
		const int g = mresp + qs;
		const ulong at = (ulong)g * KB + k;
		w[at] = update_weight(w[at], scratch[0], ssum[qs * KB + k], mu[g], iv[g]);
	}
}
#ifdef BS
// the update of the response functions as a tiled product, a[j, k] = sum_i R_ij q[i, k] : a work-group of WG items per
// block of BS states ; the block's tiles of BT bins of q (BT x KB) and of R (BS x BT) are loaded into local memory once,
// so q is read from global memory once per block of BS states ; each work-item owns SPI states x 4 replicas (KB a
// multiple of 4, BS x KB / 4 = WG x SPI) and updates them itself (no reduction)
// (the bins are split among get_num_groups(1) work-groups per block ; each writes its sums to partial[split, g, k],
// back_update adds them and updates the weights)
__kernel void back_tiled(__global const float* R, __global const float* q, __global const int* first, __global const int* last, const int j0, const int nj, const int n, const int mresp, __global float* partial, __local float* ql, __local float* rl RTAB) {
	__local int fl[BS], ll[BS], span[2], any;
	const int l = get_local_id(0), size = get_local_size(0);
	const int b0 = get_group_id(0) * BS;
	const int ns = min(BS, min(nj, mresp - j0) - b0);
	if (ns <= 0) {
		return;
	}
	const int quads = KB / 4, rows = WG / quads;
	const int kq = (l % quads) * 4, s0 = l / quads;
	for (int x = l; x < BS; x += size) {
		fl[x] = x < ns ? first[j0 + b0 + x] : 0;
		ll[x] = x < ns ? last[j0 + b0 + x] : 0;
	}
	barrier(CLK_LOCAL_MEM_FENCE);
	if (l == 0) {
		int lo = n, hi = 0;
		for (int x = 0; x < ns; ++x) {
			if (ll[x] > fl[x]) {
				lo = min(lo, fl[x]);
				hi = max(hi, ll[x]);
			}
		}
		span[0] = lo;
		span[1] = hi;
	}
	barrier(CLK_LOCAL_MEM_FENCE);
	const int nsplit = get_num_groups(1), split = get_group_id(1);
	const int per = ((span[1] - span[0] + nsplit - 1) / nsplit + BT - 1) / BT * BT;
	const int lo = span[0] + split * per, hi = min(span[1], lo + per);
	float4 acc[SPI];
	for (int x = 0; x < SPI; ++x) {
		acc[x] = (float4)(0.0f);
	}
	for (int t0 = lo; t0 < hi; t0 += BT) {
#ifdef PIECE
		// a tile none of whose states has a stored piece in these bins adds nothing : skipped by the whole work-group
		if (l == 0) {
			any = 0;
		}
		barrier(CLK_LOCAL_MEM_FENCE);
		const int p0 = t0 / PIECE, p1 = (min(hi, t0 + BT) - 1) / PIECE;
		for (int x = l; x < ns * (p1 - p0 + 1); x += size) {
			const int ss = x / (p1 - p0 + 1), p = p0 + x % (p1 - p0 + 1);
			if (fl[ss] < ll[ss] && RSTORED(b0 + ss, p * PIECE)) {
				any = 1;
			}
		}
		barrier(CLK_LOCAL_MEM_FENCE);
		if (any == 0) {
			continue;
		}
#endif
		for (int x = l; x < BT * KB; x += size) {
			const int i = t0 + x / KB;
			ql[x] = i < hi ? q[(ulong)t0 * KB + x] : 0.0f;
		}
		for (int x = l; x < BS * BT; x += size) {
			const int ss = x / BT, i = t0 + x % BT;
			float v = 0.0f;
			if (ss < ns && i >= fl[ss] && i < ll[ss]) {
				v = RV(b0 + ss, i);
			}
			rl[x] = v;
		}
		barrier(CLK_LOCAL_MEM_FENCE);
		for (int tt = 0; tt < BT; ++tt) {
			const float4 qv = vload4(0, ql + tt * KB + kq);
			for (int x = 0; x < SPI; ++x) {
				acc[x] += rl[(s0 + x * rows) * BT + tt] * qv;
			}
		}
		barrier(CLK_LOCAL_MEM_FENCE);
	}
	for (int x = 0; x < SPI; ++x) {
		const int sl = s0 + x * rows;
		if (sl < ns) {
			const int g = j0 + b0 + sl;
			vstore4(acc[x], 0, partial + ((ulong)split * mresp + g) * KB + kq);
		}
	}
}

// the sums of the splits, and the update of the response functions : one work-item per (state, replica)
__kernel void back_update(__global const float* partial, const int nsplit, const int mresp, __global const float* s, __global float* w, __global const float* mu, __global const float* iv, __global const int* active) {
	const int t = get_global_id(0);
	if (t >= mresp * KB) {
		return;
	}
	const int g = t / KB, k = t % KB;
	if (active[k] == 0) {
		return;
	}
	float a = 0.0f;
	for (int sp = 0; sp < nsplit; ++sp) {
		a += partial[((ulong)sp * mresp + g) * KB + k];
	}
	w[t] = update_weight(w[t], a, s[g], mu[g], iv[g]);
}
#endif
#endif
