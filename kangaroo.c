#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include "mul11585.h"

/* generator g = 4398046511104 = 2^42 */
static const num128 g_gen = {.t = {4398046511104ULL, 0ULL}};

/* g^x by square-and-multiply */
num128 gexp(uint64_t x)
{
    num128 result = {.t = {1ULL, 0ULL}};
    num128 base = g_gen;

    while (x != 0ULL)
    {
        if (x & 1ULL)
            result = mul11585(result, base);
        x >>= 1;
        if (x != 0ULL)
            base = mul11585(base, base);
    }
    return result;
}

/* ---------------------------------------------------------------------- */
/* Kangaroo parameters                                                    */
/* ---------------------------------------------------------------------- */

#define K 32u
#define TABLE_SIZE (1u << 22)
#define TABLE_MASK (TABLE_SIZE - 1u)

/* jump exponents e_j around mu = 2^31 */
static const uint64_t e_table[K] = {
    1140850688ULL, 1207959552ULL, 1275068416ULL, 1342177280ULL,
    1409286144ULL, 1476395008ULL, 1543503872ULL, 1610612736ULL,
    1677721600ULL, 1744830464ULL, 1811939328ULL, 1879048192ULL,
    1946157056ULL, 2013265920ULL, 2080374784ULL, 2147483648ULL,
    2214592512ULL, 2281701376ULL, 2348810240ULL, 2415919104ULL,
    2483027968ULL, 2550136832ULL, 2617245696ULL, 2684354560ULL,
    2751463424ULL, 2818572288ULL, 2885681152ULL, 2952790016ULL,
    3019898880ULL, 3087007744ULL, 3154116608ULL, 3221225472ULL};

/* precomputed g^{e_j} */
static num128 ge_table[K];
static int jumps_initialized = 0;

static void init_jumps(void)
{
    if (jumps_initialized)
        return;
    for (unsigned j = 0; j < K; j++)
        ge_table[j] = gexp(e_table[j]);
    jumps_initialized = 1;
}

/* distinguished points: about 2^-20 of all elements */
static inline int is_distinguished(num128 x)
{
    return ((x.t[0] & ((1ULL << 16) - 1ULL)) == 0ULL);
}

/* index j(x) = low bits of first limb */
static inline unsigned select_index(num128 x)
{
    return (unsigned)(x.t[0] & (K - 1u));
}

/* one jump: x -> x * g^{e_j}, returns new x and step e_j via *delta */
static inline num128 jump_step(num128 x, uint64_t *delta)
{
    unsigned j = select_index(x);
    *delta = e_table[j];
    return mul11585(x, ge_table[j]);
}

/* ---------------------------------------------------------------------- */
/* Hash table for tame traps                                              */
/* ---------------------------------------------------------------------- */

typedef struct
{
    num128 point;
    uint64_t exp;
    int used;
} trap_entry;

static trap_entry tame_table[TABLE_SIZE];

static inline uint64_t hash_num128(num128 x)
{
    return x.t[0] ^ (x.t[1] * 0x9e3779b97f4a7c15ULL);
}

static void table_clear(void)
{
    memset(tame_table, 0, sizeof(tame_table));
}

static void table_insert_tame(num128 p, uint64_t exp)
{
    uint64_t h = hash_num128(p);
    uint32_t idx = (uint32_t)(h & TABLE_MASK);

    for (;;)
    {
        if (!tame_table[idx].used)
        {
            tame_table[idx].used = 1;
            tame_table[idx].point = p;
            tame_table[idx].exp = exp;
            return;
        }
        if (tame_table[idx].point.t[0] == p.t[0] &&
            tame_table[idx].point.t[1] == p.t[1])
        {
            tame_table[idx].exp = exp;
            return;
        }
        idx = (idx + 1u) & TABLE_MASK;
    }
}

static int table_lookup(num128 p, uint64_t *exp_out)
{
    uint64_t h = hash_num128(p);
    uint32_t idx = (uint32_t)(h & TABLE_MASK);

    for (;;)
    {
        if (!tame_table[idx].used)
            return 0;
        if (tame_table[idx].point.t[0] == p.t[0] &&
            tame_table[idx].point.t[1] == p.t[1])
        {
            *exp_out = tame_table[idx].exp;
            return 1;
        }
        idx = (idx + 1u) & TABLE_MASK;
    }
}

/* ---------------------------------------------------------------------- */
/* Kangaroo discrete log in [0, 2^64 - 1]                                 */
/* ---------------------------------------------------------------------- */

uint64_t dlog64_raw(num128 target)
{
    const uint64_t W = ~0ULL; /* 2^64 - 1 */

    init_jumps();
    table_clear();

    /* tame kangaroo: start at g^{W/2} */
    uint64_t tame_exp = W >> 1;
    num128 tame = gexp(tame_exp);

    /* wild kangaroo: start at target = g^a */
    uint64_t wild_off = 0;
    num128 wild = target;

    if (is_distinguished(tame))
        table_insert_tame(tame, tame_exp);

    for (;;)
    {
        uint64_t step;

        /* tame step */
        tame = jump_step(tame, &step);
        tame_exp += step;
        if (is_distinguished(tame))
            table_insert_tame(tame, tame_exp);

        /* wild step */
        wild = jump_step(wild, &step);
        wild_off += step;
        if (is_distinguished(wild))
        {
            uint64_t tame_exp_at_collision;
            if (table_lookup(wild, &tame_exp_at_collision))
            {
                uint64_t a = tame_exp_at_collision - wild_off;

                num128 check = gexp(a);
                if (check.t[0] == target.t[0] &&
                    check.t[1] == target.t[1])
                {
                    return a;
                }
                /* if verification fails, continue walking */
            }
        }
        static uint64_t iter = 0;
        /* if (++iter % 50000000ULL == 0)
        {
            printf("iter=%llu tame_exp=%llu wild_off=%llu\n",
                   (unsigned long long)iter,
                   (unsigned long long)tame_exp,
                   (unsigned long long)wild_off);
            fflush(stdout);
        } */
    }
}

/* wrapper with requested signature */
num128 dlog64(num128 target)
{
    uint64_t a = dlog64_raw(target);
    num128 res = {.t = {a, 0ULL}};
    return res;
}

/* ---------------------------------------------------------------------- */
/* Test code for the given target                                         */
/* ---------------------------------------------------------------------- */

int main(void)
{
    const num128 target = {
        .t = {
            0x06263BF2908A7B09ULL,
            0x00071AC72AF7B138ULL}};

    printf("Computing discrete log...\n");
    uint64_t a = dlog64_raw(target);
    printf("a = %llu (0x%llX)\n",
           (unsigned long long)a,
           (unsigned long long)a);

    num128 check = gexp(a);
    printf("g^a   = 0x");
    print_num128(check);
    printf("\n");

    printf("target = 0x");
    print_num128(target);
    printf("\n");

    return 0;
}
