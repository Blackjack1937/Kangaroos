#include <stdint.h>
#include <stdio.h>
#include "mul11585.h"

static const num128 g_gen = {.t = {4398046511104ULL, 0ULL}};

num128 gexp(uint64_t x)
{
    num128 result = {.t = {1ULL, 0ULL}};
    num128 base = g_gen;

    while (x != 0ULL)
    {
        if (x & 1ULL)
        {
            result = mul11585(result, base);
        }
        x >>= 1;
        if (x != 0ULL)
        {
            base = mul11585(base, base);
        }
    }
    return result;
}

int main(void)
{
    num128 r;

    r = gexp(257ULL);
    printf("g^257 = 0x");
    print_num128(r);
    printf("\n");

    r = gexp(112123123412345ULL);
    printf("g^112123123412345 = 0x");
    print_num128(r);
    printf("\n");

    r = gexp(18014398509482143ULL);
    printf("g^18014398509482143 = 0x");
    print_num128(r);
    printf("\n");

    return 0;
}
