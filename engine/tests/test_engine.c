#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <math.h>
#include <float.h>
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

int main(void) {
    k_mem_init();
    printf("=========================================\n");
    printf("Running Soliton Engine Verification Suite\n");
    printf("=========================================\n");
    
    test_vector_arithmetic();
    test_reductions_and_stats();
    test_reduction_cancellation();
    test_even_median_finite_extremes();
    test_ipc_roundtrip();
    test_eval_parser();
    test_timestamp_extremes();
    test_timestamp_rejects_normalized_invalid_fields();
    test_exact_integer_displacements();
    
    printf("=========================================\n");
    printf("ALL ENGINE TESTS PASSED SUCCESSFULLY!\n");
    printf("Allocated bytes active: %zu\n", k_allocated_bytes());
    printf("=========================================\n");
    k_mem_cleanup();
    return 0;
}
