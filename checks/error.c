/* F(N) - 2 sqrt(N/pi) for random N in each decade up to 10^18.
 *
 * F(N) comes from recurrence (3) of the paper. Stages that share one
 * quotient are applied together, so one value costs about N^(1/3) steps.
 * A self-test compares that shortcut with the plain recurrence first.
 * Only integer arithmetic, IEEE double +, -, *, / and sqrt are used, so
 * the output does not depend on the platform when compiled with
 * -ffp-contract=off. The table is evidence about the size of the error.
 * It proves no bound. */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

enum { FIRST = 3, LAST = 18, SAMPLES = 4000 };

static uint64_t state = 88172645463325252ULL;

static uint64_t next(void) {
    state ^= state << 13;
    state ^= state >> 7;
    state ^= state << 17;
    return state;
}

/* X_k = X_{k-1} - floor(X_{k-1} / (k+1)), one stage at a time. */
static uint64_t plain(uint64_t n) {
    uint64_t x = n, d = 2;
    while (x / d) {
        x -= x / d;
        d++;
    }
    return x;
}

/* With count x before the stage of divisor d and quotient q, the quotient
 * stays q for the stages i = 0, 1, ... as long as x - iq >= q(d + i). */
static uint64_t batched(uint64_t n) {
    uint64_t x = n, d = 2;
    for (;;) {
        uint64_t q = x / d;
        if (!q) return x;
        uint64_t run = (x - q * d) / (2 * q) + 1;
        x -= run * q;
        d += run;
    }
}

int main(void) {
    const double pi = 3.14159265358979323846;
    uint64_t n, power = 1;
    int e, i;

    for (n = 1; n <= 20000; n++)
        if (plain(n) != batched(n)) return fprintf(stderr, "self-test failed at %llu\n", (unsigned long long)n), 1;
    for (i = 0; i < 1000; i++) {
        n = 1 + next() % 10000000000ULL;
        if (plain(n) != batched(n)) return fprintf(stderr, "self-test failed at %llu\n", (unsigned long long)n), 1;
    }

    printf("N F(N)\n");
    for (e = 1; e <= LAST; e++) {
        power *= 10;
        if (e >= FIRST) printf("%llu %llu\n", (unsigned long long)power, (unsigned long long)batched(power));
    }

    printf("decade, samples, mean, variance, least, greatest of F(N) - 2 sqrt(N/pi)\n");
    power = 100;
    for (e = FIRST; e < LAST; e++) {
        double sum = 0, squares = 0, least = 0, greatest = 0, mean;
        power *= 10;
        for (i = 0; i < SAMPLES; i++) {
            double error;
            n = power + next() % (9 * power);
            error = (double)batched(n) - 2 * sqrt((double)n / pi);
            sum += error;
            squares += error * error;
            if (!i || error < least) least = error;
            if (!i || error > greatest) greatest = error;
        }
        mean = sum / SAMPLES;
        printf("1e%d %d %.3f %.3f %.3f %.3f\n", e, SAMPLES, mean, squares / SAMPLES - mean * mean, least, greatest);
    }
    return 0;
}
