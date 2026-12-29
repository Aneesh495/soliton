#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include "soliton/q.h"
#include "soliton/eval.h"

static double get_scalar_float(K x) {
    if (x->t == KF_ATOM) return x->f;
    if (x->t == KJ_ATOM) return (double)x->j;
    if (x->t == KI_ATOM) return (double)x->i;
    if (x->t == KH_ATOM) return (double)x->h;
    if (x->t == KB_ATOM || x->t == KG_ATOM) return (double)x->g;
    if (x->t == KE_ATOM) return (double)x->e;
    return 0.0;
}

static int64_t get_scalar_int(K x) {
    if (x->t == KJ_ATOM) return x->j;
    if (x->t == KI_ATOM) return (int64_t)x->i;
    if (x->t == KH_ATOM) return (int64_t)x->h;
    if (x->t == KB_ATOM || x->t == KG_ATOM) return (int64_t)x->g;
    if (x->t == KF_ATOM) return (int64_t)x->f;
    return 0;
}

static bool is_numeric_atom(K x) {
    return (x->t == KB_ATOM || x->t == KG_ATOM || x->t == KH_ATOM || 
            x->t == KI_ATOM || x->t == KJ_ATOM || x->t == KE_ATOM || x->t == KF_ATOM);
}

static bool is_numeric_vec(K x) {
    return (x->t == KB_VEC || x->t == KG_VEC || x->t == KH_VEC || 
            x->t == KI_VEC || x->t == KJ_VEC || x->t == KE_VEC || x->t == KF_VEC);
}

static double get_vec_float(K x, int64_t i) {
    if (x->t == KF_VEC) return kF(x)[i];
    if (x->t == KJ_VEC) return (double)kJ(x)[i];
    if (x->t == KI_VEC) return (double)kI(x)[i];
    if (x->t == KH_VEC) return (double)kH(x)[i];
    if (x->t == KB_VEC || x->t == KG_VEC) return (double)kG(x)[i];
    if (x->t == KE_VEC) return (double)kE(x)[i];
    return 0.0;
}

K v_add(K x, K y) {
    if (!x || !y) return kerror("type");
    
    /* Atom + Atom */
    if (is_numeric_atom(x) && is_numeric_atom(y)) {
        if (x->t == KF_ATOM || y->t == KF_ATOM || x->t == KE_ATOM || y->t == KE_ATOM) {
            return kf(get_scalar_float(x) + get_scalar_float(y));
        }
        return kj(get_scalar_int(x) + get_scalar_int(y));
    }
    
    /* Atom + Vec */
    if (is_numeric_atom(x) && is_numeric_vec(y)) {
        K res = ktn(KF_VEC, y->n);
        double sx = get_scalar_float(x);
        for (int64_t i = 0; i < y->n; i++) {
            kF(res)[i] = sx + get_vec_float(y, i);
        }
        return res;
    }
    
    /* Vec + Atom */
    if (is_numeric_vec(x) && is_numeric_atom(y)) {
        K res = ktn(KF_VEC, x->n);
        double sy = get_scalar_float(y);
        for (int64_t i = 0; i < x->n; i++) {
            kF(res)[i] = get_vec_float(x, i) + sy;
        }
        return res;
    }
    
    /* Vec + Vec */
    if (is_numeric_vec(x) && is_numeric_vec(y)) {
        if (x->n != y->n) return kerror("length");
        K res = ktn(KF_VEC, x->n);
        for (int64_t i = 0; i < x->n; i++) {
            kF(res)[i] = get_vec_float(x, i) + get_vec_float(y, i);
        }
        return res;
    }
    
    return kerror("type");
}

/* Integer coordinates must be differenced before any floating-point cast.
 * At nanosecond epochs near 8e17 a double's spacing is 128 ns. */
static bool integral_atom(K x) {
    return is_numeric_atom(x) && x->t != KF_ATOM && x->t != KE_ATOM;
}

static bool integral_vec(K x) {
    return is_numeric_vec(x) && x->t != KF_VEC && x->t != KE_VEC;
}

static int64_t integer_element(K x, int64_t i) {
    if (integral_atom(x)) return get_scalar_int(x);
    if (x->t == KJ_VEC) return kJ(x)[i];
    if (x->t == KI_VEC) return kI(x)[i];
    if (x->t == KH_VEC) return kH(x)[i];
    return kG(x)[i];
}

static bool checked_sub(int64_t a, int64_t b, int64_t *out) {
    if ((b > 0 && a < INT64_MIN + b) || (b < 0 && a > INT64_MAX + b))
        return false;
    *out = a - b;
    return true;
}

K v_sub(K x, K y) {
    if (!x || !y) return kerror("type");
    
    if ((integral_atom(x) || integral_vec(x)) && (integral_atom(y) || integral_vec(y))) {
        bool xv = integral_vec(x), yv = integral_vec(y);
        if (!xv && !yv) {
            int64_t value;
            if (!checked_sub(get_scalar_int(x), get_scalar_int(y), &value)) return kerror("overflow");
            return kj(value);
        }
        if (xv && yv && x->n != y->n) return kerror("length");
        int64_t count = xv ? x->n : y->n;
        K res = ktn(KJ_VEC, count);
        if (!res) return kerror("memory");
        for (int64_t i = 0; i < count; i++) {
            if (!checked_sub(integer_element(x, i), integer_element(y, i), &kJ(res)[i])) {
                r0(res);
                return kerror("overflow");
            }
        }
        return res;
    }
    if (is_numeric_atom(x) && is_numeric_atom(y)) {
        return kf(get_scalar_float(x) - get_scalar_float(y));
    }
    if (is_numeric_atom(x) && is_numeric_vec(y)) {
        K res = ktn(KF_VEC, y->n);
        double sx = get_scalar_float(x);
        for (int64_t i = 0; i < y->n; i++) {
            kF(res)[i] = sx - get_vec_float(y, i);
        }
        return res;
    }
    if (is_numeric_vec(x) && is_numeric_atom(y)) {
        K res = ktn(KF_VEC, x->n);
        double sy = get_scalar_float(y);
        for (int64_t i = 0; i < x->n; i++) {
            kF(res)[i] = get_vec_float(x, i) - sy;
        }
        return res;
    }
    if (is_numeric_vec(x) && is_numeric_vec(y)) {
        if (x->n != y->n) return kerror("length");
        K res = ktn(KF_VEC, x->n);
        for (int64_t i = 0; i < x->n; i++) {
            kF(res)[i] = get_vec_float(x, i) - get_vec_float(y, i);
        }
        return res;
    }
    return kerror("type");
}

K v_mul(K x, K y) {
    if (!x || !y) return kerror("type");
    
    if (is_numeric_atom(x) && is_numeric_atom(y)) {
        if (x->t == KF_ATOM || y->t == KF_ATOM || x->t == KE_ATOM || y->t == KE_ATOM) {
            return kf(get_scalar_float(x) * get_scalar_float(y));
        }
        return kj(get_scalar_int(x) * get_scalar_int(y));
    }
    if (is_numeric_atom(x) && is_numeric_vec(y)) {
        K res = ktn(KF_VEC, y->n);
        double sx = get_scalar_float(x);
        for (int64_t i = 0; i < y->n; i++) {
            kF(res)[i] = sx * get_vec_float(y, i);
        }
        return res;
    }
    if (is_numeric_vec(x) && is_numeric_atom(y)) {
        K res = ktn(KF_VEC, x->n);
        double sy = get_scalar_float(y);
        for (int64_t i = 0; i < x->n; i++) {
            kF(res)[i] = get_vec_float(x, i) * sy;
        }
        return res;
    }
    if (is_numeric_vec(x) && is_numeric_vec(y)) {
        if (x->n != y->n) return kerror("length");
        K res = ktn(KF_VEC, x->n);
        for (int64_t i = 0; i < x->n; i++) {
            kF(res)[i] = get_vec_float(x, i) * get_vec_float(y, i);
        }
        return res;
    }
    return kerror("type");
}

K v_div(K x, K y) {
    if (!x || !y) return kerror("type");
    
    if (is_numeric_atom(x) && is_numeric_atom(y)) {
        double denom = get_scalar_float(y);
        if (denom == 0.0) return kf(INFINITY);
        return kf(get_scalar_float(x) / denom);
    }
    if (is_numeric_atom(x) && is_numeric_vec(y)) {
        K res = ktn(KF_VEC, y->n);
        double sx = get_scalar_float(x);
        for (int64_t i = 0; i < y->n; i++) {
            double d = get_vec_float(y, i);
            kF(res)[i] = (d == 0.0) ? INFINITY : (sx / d);
        }
        return res;
    }
    if (is_numeric_vec(x) && is_numeric_atom(y)) {
        K res = ktn(KF_VEC, x->n);
        double sy = get_scalar_float(y);
        for (int64_t i = 0; i < x->n; i++) {
            kF(res)[i] = (sy == 0.0) ? INFINITY : (get_vec_float(x, i) / sy);
        }
        return res;
    }
    if (is_numeric_vec(x) && is_numeric_vec(y)) {
        if (x->n != y->n) return kerror("length");
        K res = ktn(KF_VEC, x->n);
        for (int64_t i = 0; i < x->n; i++) {
            double d = get_vec_float(y, i);
            kF(res)[i] = (d == 0.0) ? INFINITY : (get_vec_float(x, i) / d);
        }
        return res;
    }
    return kerror("type");
}

K v_mod(K x, K y) {
    if (!x || !y) return kerror("type");
    if (is_numeric_atom(x) && is_numeric_atom(y)) {
        int64_t m = get_scalar_int(x);
        int64_t n = get_scalar_int(y);
        if (m == 0) return kj(0);
        return kj(n % m);
    }
    return kerror("type");
}

K v_min(K x, K y) {
    if (!x || !y) return kerror("type");
    if (is_numeric_atom(x) && is_numeric_atom(y)) {
        double fx = get_scalar_float(x);
        double fy = get_scalar_float(y);
        return kf(fx < fy ? fx : fy);
    }
    if (is_numeric_vec(x) && is_numeric_vec(y)) {
        if (x->n != y->n) return kerror("length");
        K res = ktn(KF_VEC, x->n);
        for (int64_t i = 0; i < x->n; i++) {
            double a = get_vec_float(x, i);
            double b = get_vec_float(y, i);
            kF(res)[i] = (a < b) ? a : b;
        }
        return res;
    }
    return kerror("type");
}

K v_max(K x, K y) {
    if (!x || !y) return kerror("type");
    if (is_numeric_atom(x) && is_numeric_atom(y)) {
        double fx = get_scalar_float(x);
        double fy = get_scalar_float(y);
        return kf(fx > fy ? fx : fy);
    }
    if (is_numeric_vec(x) && is_numeric_vec(y)) {
        if (x->n != y->n) return kerror("length");
        K res = ktn(KF_VEC, x->n);
        for (int64_t i = 0; i < x->n; i++) {
            double a = get_vec_float(x, i);
            double b = get_vec_float(y, i);
            kF(res)[i] = (a > b) ? a : b;
        }
        return res;
    }
    return kerror("type");
}

K v_neg(K x) {
    if (!x) return kerror("type");
    if (is_numeric_atom(x)) {
        if (x->t == KF_ATOM) return kf(-x->f);
        return kj(-get_scalar_int(x));
    }
    if (is_numeric_vec(x)) {
        K res = ktn(KF_VEC, x->n);
        for (int64_t i = 0; i < x->n; i++) {
            kF(res)[i] = -get_vec_float(x, i);
        }
        return res;
    }
    return kerror("type");
}

K v_abs(K x) {
    if (!x) return kerror("type");
    if (is_numeric_atom(x)) {
        double v = fabs(get_scalar_float(x));
        return (x->t == KF_ATOM) ? kf(v) : kj((int64_t)v);
    }
    if (is_numeric_vec(x)) {
        K res = ktn(KF_VEC, x->n);
        for (int64_t i = 0; i < x->n; i++) {
            kF(res)[i] = fabs(get_vec_float(x, i));
        }
        return res;
    }
    return kerror("type");
}

K v_sqrt(K x) {
    if (!x) return kerror("type");
    if (is_numeric_atom(x)) {
        return kf(sqrt(get_scalar_float(x)));
    }
    if (is_numeric_vec(x)) {
        K res = ktn(KF_VEC, x->n);
        for (int64_t i = 0; i < x->n; i++) {
            kF(res)[i] = sqrt(get_vec_float(x, i));
        }
        return res;
    }
    return kerror("type");
}

K v_exp(K x) {
    if (!x) return kerror("type");
    if (is_numeric_atom(x)) {
        return kf(exp(get_scalar_float(x)));
    }
    if (is_numeric_vec(x)) {
        K res = ktn(KF_VEC, x->n);
        for (int64_t i = 0; i < x->n; i++) {
            kF(res)[i] = exp(get_vec_float(x, i));
        }
        return res;
    }
    return kerror("type");
}

K v_log(K x) {
    if (!x) return kerror("type");
    if (is_numeric_atom(x)) {
        return kf(log(get_scalar_float(x)));
    }
    if (is_numeric_vec(x)) {
        K res = ktn(KF_VEC, x->n);
        for (int64_t i = 0; i < x->n; i++) {
            kF(res)[i] = log(get_vec_float(x, i));
        }
        return res;
    }
    return kerror("type");
}

K v_til(K x) {
    if (!x || !is_numeric_atom(x)) return kerror("type");
    int64_t n = get_scalar_int(x);
    if (n < 0) n = 0;
    K res = ktn(KJ_VEC, n);
    for (int64_t i = 0; i < n; i++) {
        kJ(res)[i] = i;
    }
    return res;
}

/* Preserve the historical IEEE left-fold behavior if an input or intermediate
 * is nonfinite. Finite sums use Neumaier's signed residual compensation. */
static double compensated_vector_sum(K x) {
    double acc = 0.0, residual = 0.0;
    for (int64_t i = 0; i < x->n; i++) {
        double value = get_vec_float(x, i);
        double next = acc + value;
        if (isfinite(acc) && isfinite(value) && isfinite(next)) {
            residual += fabs(acc) >= fabs(value)
                ? (acc - next) + value : (value - next) + acc;
        } else {
            residual = 0.0;
        }
        acc = next;
    }
    return isfinite(acc) ? acc + residual : acc;
}

/* Scale finite inputs by a power of two after an overflowing reduction.
 * Separately accumulate subnormal-scale inputs so scaling cannot erase a
 * tiny residual when huge observations subsequently cancel. */
typedef struct {
    double high, tiny, lo, hi;
    int exponent;
} scaled_reduction;

static bool finite_scaled_reduction(K x, scaled_reduction *out) {
    out->lo = INFINITY; out->hi = -INFINITY;
    (void)frexp((double)x->n, &out->exponent);
    double high = 0.0, correction = 0.0, tiny = 0.0, tinyCorrection = 0.0;
    double threshold = ldexp(DBL_MIN, out->exponent);
    for (int64_t i = 0; i < x->n; ++i) {
        double value = get_vec_float(x, i);
        if (!isfinite(value)) return false;
        out->lo = fmin(out->lo, value);
        out->hi = fmax(out->hi, value);
        if (fabs(value) < threshold) {
            double next = tiny + value;
            tinyCorrection += fabs(tiny) >= fabs(value)
                ? (tiny - next) + value : (value - next) + tiny;
            tiny = next;
        } else {
            double unit = ldexp(value, -out->exponent);
            double next = high + unit;
            correction += fabs(high) >= fabs(unit)
                ? (high - next) + unit : (unit - next) + high;
            high = next;
        }
    }
    out->high = high + correction;
    out->tiny = tiny + tinyCorrection;
    return true;
}

K v_sum(K x) {
    if (!x) return kerror("type");
    if (is_numeric_atom(x)) return r1(x);
    if (is_numeric_vec(x)) {
        double sum = compensated_vector_sum(x);
        if (isfinite(sum)) return kf(sum);
        scaled_reduction scaled;
        if (!finite_scaled_reduction(x, &scaled)) return kf(sum);
        return kf(ldexp(scaled.high, scaled.exponent) + scaled.tiny);
    }
    return kerror("type");
}

K v_avg(K x) {
    if (!x) return kerror("type");
    if (is_numeric_atom(x)) return kf(get_scalar_float(x));
    if (is_numeric_vec(x)) {
        if (x->n == 0) return kf(0.0);
        double sum = compensated_vector_sum(x);
        if (isfinite(sum)) return kf(sum / (double)x->n);
        /* The average of finite observations is bounded by their extrema,
         * even when an unscaled intermediate overflows. */
        scaled_reduction scaled;
        if (!finite_scaled_reduction(x, &scaled)) return kf(sum / (double)x->n);
        double average = scaled.high * (ldexp(1.0, scaled.exponent) / (double)x->n)
            + scaled.tiny / (double)x->n;
        return kf(fmin(scaled.hi, fmax(scaled.lo, average)));
    }
    return kerror("type");
}

/* Compute the sample deviation directly in scaled residual coordinates.
 * Variance may be outside binary64 while its square root is representable. */
static double sample_deviation(K x) {
    if (!x || !is_numeric_vec(x) || x->n < 2) return 0.0;
    double anchor = get_vec_float(x, 0);
    double scale = 0.0, absolute = 0.0;
    bool translated = true;
    for (int64_t i = 0; i < x->n; ++i) {
        double value = get_vec_float(x, i);
        if (!isfinite(value)) return NAN;
        double delta = value - anchor;
        if (!isfinite(delta)) translated = false;
        scale = fmax(scale, fabs(delta));
        absolute = fmax(absolute, fabs(value));
    }
    if (!translated) scale = absolute;
    if (scale == 0.0) return 0.0;
    double center = 0.0, correction = 0.0;
    for (int64_t i = 0; i < x->n; ++i) {
        double value = get_vec_float(x, i);
        double unit = (translated ? value - anchor : value) / scale;
        double next = center + unit;
        correction += fabs(center) >= fabs(unit) ? (center-next)+unit : (unit-next)+center;
        center = next;
    }
    center = (center + correction) / (double)x->n;
    double norm = 0.0;
    for (int64_t i = 0; i < x->n; ++i) {
        double value = get_vec_float(x, i);
        double unit = (translated ? value - anchor : value) / scale;
        norm = hypot(norm, unit - center);
    }
    return (norm / sqrt((double)(x->n - 1))) * scale;
}

K v_var(K x) {
    double deviation = sample_deviation(x);
    return kf(deviation * deviation);
}

K v_dev(K x) {
    return kf(sample_deviation(x));
}

static int compare_doubles(const void* a, const void* b) {
    double fa = *(const double*)a;
    double fb = *(const double*)b;
    if (fa < fb) return -1;
    if (fa > fb) return 1;
    return 0;
}

/* Finite-alphabet integer data (quantized measurements, flags, encodings)
 * need no full sort. Preserve the original double-conversion semantics:
 * converting sorted integers to doubles is monotone, even near INT64_MAX. */
static bool bounded_integer_median(K x, double *out) {
    if (!integral_vec(x) || x->n < 512) return false;
    int64_t lo = integer_element(x, 0), hi = lo;
    for (int64_t i = 1; i < x->n; ++i) {
        int64_t v = integer_element(x, i);
        if (v < lo) lo = v;
        if (v > hi) hi = v;
    }
    uint64_t range = (uint64_t)hi - (uint64_t)lo;
    if (range > 255) return false;
    uint64_t bins[256] = {0};
    for (int64_t i = 0; i < x->n; ++i)
        ++bins[(uint64_t)integer_element(x, i) - (uint64_t)lo];
    uint64_t rank_lo = (uint64_t)(x->n - 1) / 2, rank_hi = (uint64_t)x->n / 2;
    uint64_t cumulative = 0;
    bool lower_found = false;
    double lower = 0.0;
    for (uint64_t bin = 0; bin <= range; ++bin) {
        cumulative += bins[bin];
        if (!lower_found && cumulative > rank_lo) {
            lower = (double)(lo + (int64_t)bin);
            lower_found = true;
        }
        if (cumulative > rank_hi) {
            double upper = (double)(lo + (int64_t)bin);
            *out = x->n % 2 ? upper : 0.5 * (lower + upper);
            return true;
        }
    }
    return false;
}

/* Select the upper median without sorting the whole copy.  A three-way
 * partition consumes duplicate pivots in one pass; the work budget falls
 * back to sorting the remaining interval on adversarial inputs. */
static void select_median_rank(double *buf, size_t n, size_t rank) {
    size_t lo = 0, hi = n, budget = n;
    bool first_partition = true;
    while (hi - lo > 32) {
        if (!first_partition) {
            if (hi - lo > budget) break;
            budget -= hi - lo;
        }
        first_partition = false;
        const size_t span = hi - lo - 1;
        double sample[5] = {buf[lo], buf[lo + span/4], buf[lo + span/2],
                            buf[hi-1-span/4], buf[hi-1]};
        for (size_t i=1; i<5; ++i) {
            double v=sample[i];
            size_t j=i;
            while (j && sample[j-1]>v) {sample[j]=sample[j-1]; --j;}
            sample[j]=v;
        }
        double pivot = sample[2];
        size_t lt = lo, j = lo, gt = hi;
        while (j < gt) {
            double v = buf[j];
            if (v < pivot) {
                buf[j++] = buf[lt]; buf[lt++] = v;
            } else if (v > pivot) {
                buf[j] = buf[--gt]; buf[gt] = v;
            } else {
                ++j;
            }
        }
        if (rank < lt) hi = lt;
        else if (rank >= gt) lo = gt;
        else return;
    }
    qsort(buf + lo, hi - lo, sizeof(*buf), compare_doubles);
}

K v_med(K x) {
    if (!x || !is_numeric_vec(x) || x->n == 0) return kf(0.0);
    double histogram_median;
    if (bounded_integer_median(x, &histogram_median)) return kf(histogram_median);
    double* buf = (double*)malloc(sizeof(double) * (size_t)x->n);
    bool select = x->n >= 1024, pos_zero = false, neg_zero = false;
    bool ascending = true, descending = true;
    if (!select) {
        for (int64_t i=0; i<x->n; ++i) buf[i]=get_vec_float(x,i);
    } else {
        /* Preserve the existing sort for nonfinite and mixed signed-zero
         * inputs, where equal-element ordering can affect the result. */
        for (int64_t i = 0; i < x->n; i++) {
            double v = buf[i] = get_vec_float(x, i);
            if (!select) continue;
            if (!isfinite(v)) select = false;
            if (v == 0.0) {
                if (signbit(v)) neg_zero = true; else pos_zero = true;
                if (pos_zero && neg_zero) select = false;
            }
            if (i) {
                if (v < buf[i-1]) ascending = false;
                if (v > buf[i-1]) descending = false;
            }
        }
    }
    const size_t rank = (size_t)x->n / 2;
    if (select && descending && !ascending) {
        /* Reverse the median pair only; no need to reorder the copy. */
        const size_t opposite = (size_t)x->n - 1 - rank;
        double t = buf[rank]; buf[rank] = buf[opposite]; buf[opposite] = t;
    } else if (select && !ascending) {
        select_median_rank(buf, (size_t)x->n, rank);
        if (!(x->n % 2)) {
            double lower = buf[0];
            for (size_t i = 1; i < rank; ++i)
                if (buf[i] > lower) lower = buf[i];
            buf[rank-1] = lower;
        }
    } else if (!select) {
        qsort(buf, (size_t)x->n, sizeof(double), compare_doubles);
    }
    double res;
    if (x->n % 2 == 1) {
        res = buf[x->n / 2];
    } else {
        double a = buf[(x->n / 2) - 1], b = buf[x->n / 2];
        double sum = a + b;
        /* Preserve subnormal contributions by rounding once when the sum
         * is representable; only halve first for finite overflow. */
        res = isfinite(sum) || !isfinite(a) || !isfinite(b)
            ? 0.5 * sum : 0.5 * a + 0.5 * b;
    }
    free(buf);
    return kf(res);
}
