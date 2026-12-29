#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <math.h>
#include <float.h>
#include <time.h>
#include "soliton/q.h"
#include "soliton/eval.h"
#include "soliton/ipc.h"

static void test_vector_arithmetic(void) {
    printf("[TEST] Vector arithmetic...\n");
    K a = ktn(KF_VEC, 4);
    K b = ktn(KF_VEC, 4);
    for (int i = 0; i < 4; i++) {
        kF(a)[i] = (double)(i + 1);
        kF(b)[i] = 10.0;
    }
    K c = v_add(a, b);
    assert(c->t == KF_VEC);
    assert(c->n == 4);
    assert(kF(c)[0] == 11.0);
    assert(kF(c)[3] == 14.0);
    r0(a);
    r0(b);
    r0(c);
    printf("  PASS: Vector arithmetic verified.\n");
}

static void test_reductions_and_stats(void) {
    printf("[TEST] Statistical reductions...\n");
    K x = ktn(KF_VEC, 5);
    for (int i = 0; i < 5; i++) {
        kF(x)[i] = (double)(i + 1); /* 1, 2, 3, 4, 5 */
    }
    K s = v_sum(x);
    assert(s->t == KF_ATOM);
    assert(s->f == 15.0);
    r0(s);
    
    K m = v_avg(x);
    assert(m->t == KF_ATOM);
    assert(m->f == 3.0);
    r0(m);
    
    K med = v_med(x);
    assert(med->t == KF_ATOM);
    assert(med->f == 3.0);
    r0(med);
    
    r0(x);
    printf("  PASS: Statistical reductions verified.\n");
}

static void test_reduction_cancellation(void) {
    const double big = 0x1p56;
    const double cases[][3] = {{big,1,-big},{1,big,-big},{-big,1,big},
                              {big,-big,1},{-big,big,1},{1,-big,big}};
    K x = ktn(KF_VEC,3);
    for (size_t i=0; i<sizeof cases/sizeof cases[0]; i++) {
        memcpy(kF(x), cases[i], sizeof cases[i]);
        K s = v_sum(x), m = v_avg(x);
        assert(s->f == 1.0 && m->f == 1.0/3.0);
        r0(s); r0(m);
    }
    kF(x)[0] = INFINITY; kF(x)[1] = 1.0; kF(x)[2] = 2.0;
    K s = v_sum(x); assert(isinf(s->f) && s->f > 0); r0(s);
    kF(x)[2] = -INFINITY;
    s = v_sum(x); assert(isnan(s->f)); r0(s);
    r0(x);
    puts("  PASS: Cancellation and IEEE exceptional reductions verified.");
}

static void test_finite_sum_after_intermediate_overflow(void) {
    K x = ktn(KF_VEC, 5);
    const double tiny = nextafter(0.0, 1.0);
    const double cases[][5] = {
        {DBL_MAX, DBL_MAX, -DBL_MAX, -DBL_MAX, 10.0},
        {-DBL_MAX, -DBL_MAX, DBL_MAX, DBL_MAX, -10.0},
        {DBL_MAX, DBL_MAX, -DBL_MAX, -DBL_MAX, tiny},
        {DBL_MAX, DBL_MAX, -DBL_MAX, 0.0, 0.0},
        {-DBL_MAX, -DBL_MAX, DBL_MAX, 0.0, 0.0},
        {DBL_MAX, DBL_MAX, 0.0, 0.0, 0.0}
    };
    const double expected[] = {10.0, -10.0, tiny, DBL_MAX, -DBL_MAX, INFINITY};
    for (size_t i = 0; i < sizeof expected / sizeof expected[0]; ++i) {
        memcpy(kF(x), cases[i], sizeof cases[i]);
        K result = v_sum(x);
        assert(result->f == expected[i]);
        r0(result);
    }
    r0(x);
    puts("  PASS: Finite sums recover after intermediate overflow, preserving tiny residuals.");
}

static void test_finite_average_with_overflowing_sum(void) {
    K x = ktn(KF_VEC, 2);
    kF(x)[0] = DBL_MAX; kF(x)[1] = DBL_MAX;
    K sum = v_sum(x), mean = v_avg(x);
    assert(isinf(sum->f));
    assert(mean->f == DBL_MAX);
    r0(sum); r0(mean);
    kF(x)[0] = -DBL_MAX; kF(x)[1] = -DBL_MAX;
    mean = v_avg(x); assert(mean->f == -DBL_MAX); r0(mean); r0(x);

    x = ktn(KF_VEC, 3);
    kF(x)[0] = DBL_MAX; kF(x)[1] = DBL_MAX; kF(x)[2] = -DBL_MAX;
    mean = v_avg(x);
    assert(isfinite(mean->f) && fabs(mean->f / (DBL_MAX / 3.0) - 1.0) < 1e-14);
    r0(mean); r0(x);

    x = ktn(KF_VEC, 5);
    const double values[] = {DBL_MAX, DBL_MAX, -DBL_MAX, -DBL_MAX, 10.0};
    memcpy(kF(x), values, sizeof values);
    mean = v_avg(x); assert(mean->f == 2.0); r0(mean);
    kF(x)[0] = INFINITY;
    mean = v_avg(x); assert(isinf(mean->f) && mean->f > 0); r0(mean);
    kF(x)[1] = -INFINITY;
    mean = v_avg(x); assert(isnan(mean->f)); r0(mean); r0(x);
    puts("  PASS: Finite averages survive overflowing sums without changing IEEE nonfinite inputs.");
}

static void test_ipc_roundtrip(void) {
    printf("[TEST] IPC wire protocol roundtrip...\n");
    K orig = ktn(KF_VEC, 3);
    kF(orig)[0] = 3.14159;
    kF(orig)[1] = 2.71828;
    kF(orig)[2] = 1.41421;
    
    size_t len = 0;
    uint8_t* wire = ipc_serialize(orig, IPC_SYNC, &len);
    assert(wire != NULL);
    assert(len > 8);
    
    uint8_t msg_type = 0;
    K decoded = ipc_deserialize(wire, len, &msg_type);
    assert(msg_type == IPC_SYNC);
    assert(decoded->t == KF_VEC);
    assert(decoded->n == 3);
    assert(kF(decoded)[0] == kF(orig)[0]);
    assert(kF(decoded)[1] == kF(orig)[1]);
    
    free(wire);
    r0(orig);
    r0(decoded);
    printf("  PASS: IPC roundtrip verified.\n");
}

static void test_eval_parser(void) {
    printf("[TEST] Expression parser and environment...\n");
    Env* env = env_new(NULL);
    
    K res1 = q_eval_string(env, "a: 10; b: 25; a + b");
    assert(res1 != NULL);
    assert(res1->j == 35);
    r0(res1);
    
    K res2 = q_eval_string(env, "2 * 3 + 4");
    /* Right to left: 3 + 4 = 7; 2 * 7 = 14 */
    assert(res2->j == 14);
    r0(res2);
    
    env_free(env);
    printf("  PASS: Parser and evaluation verified.\n");
}

static void test_exact_integer_displacements(void) {
    const int64_t origin = INT64_C(800000000000000000);
    K a = ktn(KJ_VEC, 4), base = kj(origin), b = ktn(KJ_VEC, 4);
    int64_t expected[] = {-3, 0, 1, 17};
    for (int i = 0; i < 4; i++) {
        kJ(a)[i] = origin + expected[i];
        kJ(b)[i] = origin;
    }
    K ab = v_sub(a, b), ax = v_sub(a, base), xa = v_sub(base, a);
    assert(ab->t == KJ_VEC && ax->t == KJ_VEC && xa->t == KJ_VEC);
    for (int i = 0; i < 4; i++) {
        assert(kJ(ab)[i] == expected[i]);
        assert(kJ(ax)[i] == expected[i]);
        assert(kJ(xa)[i] == -expected[i]);
    }
    K maximum = kj(INT64_MAX), negative = kj(-1), minimum = kj(INT64_MIN), one = kj(1);
    K over = v_sub(maximum, negative), under = v_sub(minimum, one);
    assert(over->t == XE_ERR && under->t == XE_ERR);
    K fp = kf(1.5);
    K mixed = v_sub(a, fp);
    assert(mixed->t == KF_VEC);
    K edge = ktn(KJ_VEC, 1);
    kJ(edge)[0] = INT64_MIN;
    K vector_under = v_sub(edge, one);
    assert(vector_under->t == XE_ERR);
    r0(a); r0(b); r0(base); r0(ab); r0(ax); r0(xa);
    r0(maximum); r0(negative); r0(minimum); r0(one); r0(over); r0(under);
    r0(mixed); r0(fp); r0(edge); r0(vector_under);
    printf("  PASS: Exact integer displacement and overflow handling.\n");
}

static void test_timestamp_extremes(void) {
    struct { int64_t value; const char* expected; } cases[] = {
        {INT64_MIN, "1707.09.22D00:12:43.145224192"},
        {INT64_MAX, "2292.04.10D23:47:16.854775807"},
        {-1, "1999.12.31D23:59:59.999999999"},
        {0, "2000.01.01D00:00:00.000000000"}
    };
    for (size_t i = 0; i < sizeof(cases)/sizeof(cases[0]); i++) {
        char buffer[64];
        q_format_timestamp(cases[i].value, buffer, sizeof(buffer));
        assert(strcmp(buffer, cases[i].expected) == 0);
        assert(q_parse_timestamp(buffer) == cases[i].value);
    }
    printf("  PASS: Full signed timestamp range round-trips.\n");
}

static void test_even_median_finite_extremes(void) {
    K x = ktn(KF_VEC, 2);
    const double small = nextafter(0.0, 1.0);
    const double values[][3] = {{DBL_MAX,DBL_MAX,DBL_MAX},
        {-DBL_MAX,-DBL_MAX,-DBL_MAX}, {DBL_MAX,-DBL_MAX,0.0},
        {small,small,small}, {small,3*small,2*small}, {small,0.0,0.0}};
    for (size_t i=0; i<sizeof values/sizeof values[0]; i++) {
        for (int reverse=0; reverse<2; reverse++) {
            kF(x)[0] = values[i][reverse]; kF(x)[1] = values[i][1-reverse];
            K m = v_med(x);
            assert(m->t == KF_ATOM && m->f == values[i][2]);
            r0(m);
        }
    }
    r0(x);
    puts("  PASS: Even median finite extrema and subnormal controls.");
}

static int median_reference_compare(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static double median_reference(const int64_t *values, size_t n) {
    double *copy = malloc(n * sizeof(*copy));
    assert(copy);
    for (size_t i = 0; i < n; ++i) copy[i] = (double)values[i];
    qsort(copy, n, sizeof(*copy), median_reference_compare);
    double out = n % 2 ? copy[n/2] : 0.5 * (copy[n/2-1] + copy[n/2]);
    free(copy);
    return out;
}

static void test_wide_median_selection(void) {
    uint32_t state = 0xe5159a3u;
    const size_t lengths[] = {1,2,31,1023,1024,1025,2048,2049,65536};
    for (size_t j=0; j<sizeof lengths/sizeof lengths[0]; ++j) {
        size_t n=lengths[j];
        for (int shape=0; shape<12; ++shape) {
            K x=ktn(KF_VEC,(int64_t)n);
            double *reference=malloc(n*sizeof(*reference));
            double *original=malloc(n*sizeof(*original));
            assert(reference && original);
            for(size_t i=0; i<n; ++i) {
                state=state*1664525u+1013904223u;
                double v=0.0;
                switch(shape) {
                case 0: v=(double)state/3.0; break;
                case 1: v=(double)i+0.25; break;
                case 2: v=(double)(n-i)+0.25; break;
                case 3: v=(double)(i%7)+0.25; break;
                case 4: v=(double)(i<=n/2?i:n-i)+0.25; break;
                case 5: v=-3.0; break;
                case 6: v=i%2? DBL_MAX:-DBL_MAX; break;
                case 7: v=(double)(i%5)*nextafter(0.0,1.0); break;
                case 8: v=i%2? -0.0:0.0; break;
                case 9: v=i%7? (double)state:INFINITY; break;
                case 10: v=i%7? (double)state:NAN; break;
                default: v=DBL_MAX; break;
                }
                reference[i]=original[i]=kF(x)[i]=v;
            }
            qsort(reference,n,sizeof(*reference),median_reference_compare);
            double a=reference[(n-1)/2], b=reference[n/2], expected=b;
            if (!(n%2)) {
                double sum=a+b;
                expected=isfinite(sum)||!isfinite(a)||!isfinite(b)
                    ? 0.5*sum : 0.5*a+0.5*b;
            }
            K result=v_med(x);
            assert(result->t==KF_ATOM);
            assert((isnan(expected)&&isnan(result->f)) ||
                   (expected==result->f && (expected!=0.0 || signbit(expected)==signbit(result->f))));
            assert(memcmp(original,kF(x),n*sizeof(*original))==0);
            r0(result);r0(x);free(reference);free(original);
        }
    }
    puts("  PASS: Wide medians match sorted oracle for 108 shapes, preserving input bytes.");
}

static void test_bounded_integer_median(void) {
    uint32_t state = 0x13579bdfu;
    const int64_t starts[] = {-1000,0,INT64_MIN,INT64_MAX-255,9007199254740992LL};
    const size_t lengths[] = {511,512,513,1024,1025};
    for (size_t base = 0; base < sizeof starts / sizeof starts[0]; ++base) {
        for (size_t ix = 0; ix < sizeof lengths / sizeof lengths[0]; ++ix) {
            size_t n = lengths[ix];
            K xs = ktn(KJ_VEC, (int64_t)n);
            for (size_t i = 0; i < n; ++i) {
                state = state * 1664525u + 1013904223u;
                kJ(xs)[i] = starts[base] + (int64_t)(state >> 24);
            }
            double expected = median_reference(kJ(xs),n);
            K result = v_med(xs);
            assert(result->t == KF_ATOM && result->f == expected);
            r0(result);r0(xs);
        }
    }
    K wide = ktn(KJ_VEC, 512);
    for (int i=0;i<512;i++) kJ(wide)[i] = i%2 ? INT64_MAX : INT64_MIN;
    K fallback=v_med(wide);
    assert(fallback->f==median_reference(kJ(wide),512));
    r0(fallback);r0(wide);
    K bytes = ktn(KG_VEC,513);
    K shorts = ktn(KH_VEC,513);
    K ints = ktn(KI_VEC,513);
    K flags = ktn(KB_VEC,513);
    for(int i=0;i<513;i++){
        kG(bytes)[i]=(unsigned char)(i%256);
        kH(shorts)[i]=(short)(i%256-100);
        kI(ints)[i]=i%256-100;
        kG(flags)[i]=(unsigned char)(i%2);
    }
    K m1=v_med(bytes), m2=v_med(shorts), m3=v_med(ints), m4=v_med(flags);
    assert(m1->f==127 && m2->f==27 && m3->f==27 && m4->f==0);
    r0(m1);r0(m2);r0(m3);r0(m4);r0(bytes);r0(shorts);r0(ints);r0(flags);

    const int n=262144;
    K sample=ktn(KJ_VEC,n);
    for(int i=0;i<n;i++){
        state=state*1664525u+1013904223u;
        kJ(sample)[i]=(int64_t)(state>>24)-128;
    }
    double baseline=median_reference(kJ(sample),n);
    clock_t start=clock();
    for(int i=0;i<6;i++)assert(median_reference(kJ(sample),n)==baseline);
    double sort_ms=1000.0*(clock()-start)/CLOCKS_PER_SEC;
    start=clock();
    for(int i=0;i<6;i++){K m=v_med(sample);assert(m->f==baseline);r0(m);}
    double histogram_ms=1000.0*(clock()-start)/CLOCKS_PER_SEC;
    printf("  PASS: Bounded integer medians match independent sorted doubles; 6 x %d CPU ms sort=%.3f native=%.3f\n",n,sort_ms,histogram_ms);
    r0(sample);
}

static void test_timestamp_rejects_normalized_invalid_fields(void) {
    const char *bad[] = {
        "2023.02.29D12:00:00.000000001", "2024.02.30D12:00:00.000000001",
        "2024.13.01D00:00:00.000000001", "2024.01.00D00:00:00.000000001",
        "2024.01.01D24:00:00.000000001", "2024.01.01D00:60:00.000000001",
        "2024.01.01D00:00:60.000000001", "2024.01.01D00:00:00.1000000000",
        "2024.01.01D00:00:00garbage", "2024.01.01D00:00:00.",
        "2024.01.01D00:00:00.000000001junk"
    };
    for (size_t i=0; i<sizeof bad/sizeof bad[0]; ++i)
        assert(q_parse_timestamp(bad[i]) == 0);
    const char *good="2024.02.29D12:34:56.012345678";
    int64_t tick=q_parse_timestamp(good);
    assert(tick!=0);
    char formatted[64]; q_format_timestamp(tick, formatted, sizeof formatted);
    assert(strcmp(good,formatted)==0);
    assert(q_parse_timestamp("2024.02.29D12:34:56")==q_parse_timestamp("2024.02.29D12:34:56.000000000"));
    puts("  PASS: Reject impossible civil timestamps without normalization.");
}

static void test_integer_comparison_precision(void) {
    const int64_t base = INT64_C(9007199254740992);
    K a = kj(base), b = kj(base + 1), c = kj(base + 2);
    K eq = v_eq(a, b), lt = v_lt(a, b), gt = v_gt(b, a);
    assert(eq->t == KB_ATOM && !eq->g);
    assert(lt->t == KB_ATOM && lt->g && gt->t == KB_ATOM && gt->g);
    r0(eq); r0(lt); r0(gt);
    K left = ktn(KJ_VEC, 3), right = ktn(KJ_VEC, 3);
    kJ(left)[0] = base; kJ(left)[1] = INT64_MIN; kJ(left)[2] = INT64_MAX;
    kJ(right)[0] = base + 1; kJ(right)[1] = INT64_MIN + 1; kJ(right)[2] = INT64_MAX - 1;
    eq = v_eq(left, right); lt = v_lt(left, right); gt = v_gt(left, right);
    assert(eq->t == KB_VEC && eq->n == 3 && !kG(eq)[0] && !kG(eq)[1] && !kG(eq)[2]);
    assert(kG(lt)[0] && kG(lt)[1] && !kG(lt)[2]);
    assert(!kG(gt)[0] && !kG(gt)[1] && kG(gt)[2]);
    r0(eq); r0(lt); r0(gt);
    eq = v_eq(a, left); assert(kG(eq)[0] && !kG(eq)[1] && !kG(eq)[2]); r0(eq);
    lt = v_lt(left, c); assert(kG(lt)[0] && kG(lt)[1] && !kG(lt)[2]); r0(lt);
    eq = v_match(left, right); assert(!eq->g); r0(eq);
    r0(a); r0(b); r0(c); r0(left); r0(right);
    puts("  PASS: Exact integral comparisons and matches beyond binary64 precision.");
}


static void test_variance_and_deviation_scaled_residuals(void) {
    puts("[TEST] Finite variance and deviation scaled residuals...");
    K x = ktn(KF_VEC, 3);
    kF(x)[0] = 1e154; kF(x)[1] = -1e154; kF(x)[2] = 0;
    K v = v_var(x), d = v_dev(x);
    assert(isfinite(v->f) && fabs(v->f / 1e308 - 1.0) < 1e-14);
    assert(isfinite(d->f) && fabs(d->f / 1e154 - 1.0) < 1e-14);
    r0(v); r0(d); r0(x);
    x = ktn(KF_VEC, 2);
    kF(x)[0] = 1e200; kF(x)[1] = -1e200;
    d = v_dev(x); assert(isfinite(d->f) && fabs(d->f / 1e200 - sqrt(2.0)) < 1e-14); r0(d);
    kF(x)[0] = 1e-200; kF(x)[1] = -1e-200;
    d = v_dev(x); assert(d->f > 0 && fabs(d->f / 1e-200 - sqrt(2.0)) < 1e-14); r0(d);
    kF(x)[0] = DBL_MAX; kF(x)[1] = DBL_MAX;
    v = v_var(x); d = v_dev(x);
    assert(v->f == 0.0 && d->f == 0.0); r0(v); r0(d); r0(x);
    puts("  PASS: Finite variance/deviation, tiny and equal huge values.");
}


static void test_batch_integer_find(void) {
    const int64_t base = INT64_C(9007199254740992);
    const int sizes[] = {0,1,31,256,2048};
    const int probes[] = {0,1,7,32,128,256};
    for(size_t a=0;a<sizeof sizes/sizeof sizes[0];++a)
    for(size_t b=0;b<sizeof probes/sizeof probes[0];++b) {
        int n=sizes[a], m=probes[b];
        K x=ktn(KJ_VEC,n), y=ktn(KJ_VEC,m);
        for(int i=0;i<n;++i) kJ(x)[i]=base+(i*37%503);
        if(n>3){kJ(x)[0]=INT64_MIN;kJ(x)[1]=INT64_MAX;kJ(x)[3]=INT64_MIN;}
        for(int j=0;j<m;++j) kJ(y)[j]=base+(j*29%503);
        if(m>3){kJ(y)[0]=INT64_MIN;kJ(y)[1]=INT64_MAX;kJ(y)[2]=base+900;kJ(y)[3]=INT64_MIN;}
        K result=v_find(x,y);
        assert(result->t==KJ_VEC && result->n==m);
        for(int j=0;j<m;++j) {
            int64_t i=0;
            while(i<n && kJ(x)[i]!=kJ(y)[j])++i;
            assert(kJ(result)[j]==i);
            K atom=kj(kJ(y)[j]), scalar=v_find(x,atom);
            assert(scalar->t==KJ_ATOM && scalar->j==i);
            r0(atom);r0(scalar);
        }
        r0(result);r0(y);r0(x);
    }
    for(size_t a=0;a<sizeof sizes/sizeof sizes[0];++a)
    for(size_t b=0;b<sizeof probes/sizeof probes[0];++b) {
        int n=sizes[a], m=probes[b];
        K x=ktn(KF_VEC,n), y=ktn(KF_VEC,m);
        for(int i=0;i<n;++i) kF(x)[i]=(double)(i*37%503)-250.0;
        if(n>4){kF(x)[0]=NAN;kF(x)[1]=-0.0;kF(x)[2]=0.0;kF(x)[3]=INFINITY;kF(x)[4]=-INFINITY;}
        for(int j=0;j<m;++j) kF(y)[j]=(double)(j*29%503)-250.0;
        if(m>4){kF(y)[0]=NAN;kF(y)[1]=0.0;kF(y)[2]=-0.0;kF(y)[3]=INFINITY;kF(y)[4]=-INFINITY;}
        K result=v_find(x,y);
        assert(result->t==KJ_VEC && result->n==m);
        for(int j=0;j<m;++j) {
            int64_t i=0;
            while(i<n && kF(x)[i]!=kF(y)[j])++i;
            assert(kJ(result)[j]==i);
            K atom=kf(kF(y)[j]), scalar=v_find(x,atom);
            assert(scalar->t==KJ_ATOM && scalar->j==i);
            r0(atom);r0(scalar);
        }
        r0(result);r0(y);r0(x);
    }
    Env* env=env_new(NULL);
    K parsed=q_eval_string(env,"10 20 10 ? 10 30");
    assert(parsed->t==KJ_VEC && parsed->n==2 && kJ(parsed)[0]==0 && kJ(parsed)[1]==3);
    r0(parsed);env_free(env);
    puts("  PASS: Batch numeric find matches literal and scalar first-index oracles for 60 shapes and q parser.");
}

int main(void) {
    k_mem_init();
    printf("=========================================\n");
    printf("Running Soliton Engine Verification Suite\n");
    printf("=========================================\n");
    
    test_vector_arithmetic();
    test_reductions_and_stats();
    test_reduction_cancellation();
    test_finite_average_with_overflowing_sum();
    test_finite_sum_after_intermediate_overflow();
    test_variance_and_deviation_scaled_residuals();
    test_even_median_finite_extremes();
    test_bounded_integer_median();
    test_wide_median_selection();
    test_ipc_roundtrip();
    test_eval_parser();
    test_timestamp_extremes();
    test_timestamp_rejects_normalized_invalid_fields();
    test_exact_integer_displacements();
    test_integer_comparison_precision();
    test_batch_integer_find();
    
    printf("=========================================\n");
    printf("ALL ENGINE TESTS PASSED SUCCESSFULLY!\n");
    printf("Allocated bytes active: %zu\n", k_allocated_bytes());
    printf("=========================================\n");
    k_mem_cleanup();
    return 0;
}
