#if defined(__linux__) && !defined(_DEFAULT_SOURCE)
#define _DEFAULT_SOURCE
#endif

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <time.h>
#include "soliton/q.h"

/* Days between Unix epoch (1970.01.01) and kdb epoch (2000.01.01) */
#define KDB_EPOCH_DAYS 10957
#define NANOS_PER_SEC 1000000000LL
#define KDB_EPOCH_SECONDS ((int64_t)KDB_EPOCH_DAYS * 86400LL)

/* Compose a relative timestamp without overflowing intermediate Unix nanoseconds. */
static int64_t relative_timestamp(int64_t sec, int64_t nanos) {
    if (nanos < 0 || nanos >= NANOS_PER_SEC) return 0;
    const int64_t lo_sec = INT64_MIN / NANOS_PER_SEC - 1;
    const int64_t lo_nanos = NANOS_PER_SEC + INT64_MIN % NANOS_PER_SEC;
    if (sec < lo_sec || sec > INT64_MAX / NANOS_PER_SEC) return 0;
    if (sec == lo_sec) {
        if (nanos < lo_nanos) return 0;
        return INT64_MIN + (nanos - lo_nanos);
    }
    if (sec == INT64_MAX / NANOS_PER_SEC && nanos > INT64_MAX % NANOS_PER_SEC) return 0;
    return sec * NANOS_PER_SEC + nanos;
}

int64_t q_now_timestamp(void) {
    struct timespec ts;
    clock_gettime(CLOCK_REALTIME, &ts);
    return relative_timestamp((int64_t)ts.tv_sec - KDB_EPOCH_SECONDS, ts.tv_nsec);
}

int32_t q_now_date(void) {
    time_t t = time(NULL);
    int64_t days_unix = t / 86400;
    return (int32_t)(days_unix - KDB_EPOCH_DAYS);
}

int32_t q_now_time(void) {
    struct timespec ts;
    clock_gettime(CLOCK_REALTIME, &ts);
    time_t sec = ts.tv_sec % 86400;
    return (int32_t)(sec * 1000 + ts.tv_nsec / 1000000);
}

void q_format_timestamp(int64_t nanos, char* buf, size_t buf_sz) {
    time_t sec = (time_t)(nanos / NANOS_PER_SEC + KDB_EPOCH_SECONDS);
    int64_t rem_nanos = nanos % NANOS_PER_SEC;
    if (rem_nanos < 0) {
        rem_nanos += NANOS_PER_SEC;
        sec -= 1;
    }
    struct tm tm_buf;
    if (!gmtime_r(&sec, &tm_buf)) {
        if (buf_sz) buf[0] = '\0';
        return;
    }
    snprintf(buf, buf_sz, "%04d.%02d.%02dD%02d:%02d:%02d.%09lld",
             tm_buf.tm_year + 1900, tm_buf.tm_mon + 1, tm_buf.tm_mday,
             tm_buf.tm_hour, tm_buf.tm_min, tm_buf.tm_sec,
             (long long)rem_nanos);
}

int64_t q_parse_timestamp(const char* s) {
    int year, month, day, hour, min, sec, used = 0;
    int64_t nanos = 0;
    if (!s || sscanf(s, "%04d.%02d.%02dD%02d:%02d:%02d%n",
                   &year, &month, &day, &hour, &min, &sec, &used) != 6 || used <= 0)
        return 0;
    if (year < 1 || month < 1 || month > 12 || day < 1 || day > 31 ||
        hour < 0 || hour > 23 || min < 0 || min > 59 || sec < 0 || sec > 59)
        return 0;
    const char *rest = s + used;
    if (*rest) {
        if (*rest++ != '.') return 0;
        int digits = 0;
        while (*rest >= '0' && *rest <= '9') {
            if (++digits > 9) return 0;
            nanos = nanos * 10 + (*rest++ - '0');
        }
        if (!digits || *rest) return 0;
    }
    struct tm tm_val;
    memset(&tm_val, 0, sizeof(tm_val));
    tm_val.tm_year = year - 1900;
    tm_val.tm_mon = month - 1;
    tm_val.tm_mday = day;
    tm_val.tm_hour = hour;
    tm_val.tm_min = min;
    tm_val.tm_sec = sec;
    time_t t = timegm(&tm_val);
    // timegm normalizes impossible dates: verify the actual civil fields.
    struct tm canonical;
    if (!gmtime_r(&t, &canonical) || canonical.tm_year != year - 1900 ||
        canonical.tm_mon != month - 1 || canonical.tm_mday != day ||
        canonical.tm_hour != hour || canonical.tm_min != min || canonical.tm_sec != sec)
        return 0;
    return relative_timestamp((int64_t)t - KDB_EPOCH_SECONDS, nanos);
}
