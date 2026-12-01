/* Build with the configured GMP-ECM 7.0.6 source tree on the include path.
   Including ecm.c exposes its static stock stage and official Lucas decoder.
   All four arms use the same upstream point and modular arithmetic. */
#include <assert.h>
#include <time.h>
#include "ecm.c"
#ifdef NDEBUG
#error Compile the benchmark with assertions enabled
#endif

enum { SLOTS = 32, DOUBLE_MARK = 255 };
typedef struct { unsigned char left, right, difference; } operation;

static void dump_chains(unsigned long bound, const char *name)
{
    FILE *codes = fopen(name, "rb");
    assert(codes);
    prime_info_t info;
    prime_info_init(info);
    for (unsigned long p = 2; p <= bound; p = getprime_mt(info)) {
        chain_element chain[64] = {{0}};
        chain[0].value = 1;
        chain[1].value = 2;
        chain[2].value = 3;
        chain[2].comp_offset_2 = chain[2].dif_offset = 1;
        uint64_t code = 0;
        if (p >= 11) assert(fread(&code, sizeof(code), 1, codes) == 1);
        unsigned length = generate_Lucas_chain(p, code, chain);
        printf("%lu", p);
        for (unsigned i = 1; i <= length; i++) {
            chain_element s = chain[i];
            printf(" %u,%u,%u", s.comp_offset_1, s.comp_offset_2,
                   s.dif_offset ? s.dif_offset : DOUBLE_MARK);
        }
        puts("");
    }
    prime_info_clear(info);
    fclose(codes);
}

static uint64_t now(clockid_t type)
{
    struct timespec ts;
    assert(clock_gettime(type, &ts) == 0);
    return (uint64_t)ts.tv_sec * 1000000000 + ts.tv_nsec;
}

static operation *load_tape(const char *path, size_t *length)
{
    FILE *in = fopen(path,"rb");
    assert(in && fseek(in,0,SEEK_END)==0);
    long bytes = ftell(in);
    assert(bytes > 0 && bytes % sizeof(operation) == 0 && !fseek(in,0,SEEK_SET));
    operation *ops = malloc((size_t)bytes);
    assert(ops && fread(ops,1,(size_t)bytes,in)==(size_t)bytes);
    fclose(in);
    *length = (size_t)bytes/sizeof(operation);
    return ops;
}

static void replay(mpz_t factor, mpres_t x, const mpres_t A, mpmod_t mod,
                   const operation *ops, size_t length)
{
    mpres_t xs[SLOTS], zs[SLOTS], b, u, v, w;
    for (size_t j=0; j<SLOTS; j++) {
        mpres_init(xs[j],mod);
        mpres_init(zs[j],mod);
    }
    mpres_init(b,mod); mpres_init(u,mod); mpres_init(v,mod); mpres_init(w,mod);
    mpres_set(xs[0],x,mod);
    mpres_set_ui(zs[0],1,mod);
    mpres_add_ui(b,A,2,mod);
    mpres_div_2exp(b,b,2,mod);
    unsigned cursor = 0;
    for (size_t i=0; i<length; i++) {
        operation op = ops[i];
        unsigned dst = (cursor+1) % SLOTS;
        unsigned a = (cursor-op.left) % SLOTS;
        if (op.difference == DOUBLE_MARK) {
            duplicate(xs[dst],zs[dst],xs[a],zs[a],mod,b,u,v,w);
        } else {
            unsigned c = (cursor-op.right) % SLOTS;
            unsigned d = (cursor-op.difference) % SLOTS;
            add3(xs[dst],zs[dst],xs[a],zs[a],xs[c],zs[c],xs[d],zs[d],mod,u,v,w);
        }
        cursor = dst;
    }
    if (mpres_invert(u,zs[cursor],mod)) {
        mpres_mul(x,xs[cursor],u,mod);
    } else {
        mpres_gcd(factor,zs[cursor],mod);
    }
    for (size_t j=0; j<SLOTS; j++) {
        mpres_clear(xs[j],mod);
        mpres_clear(zs[j],mod);
    }
    mpres_clear(b,mod); mpres_clear(u,mod); mpres_clear(v,mod); mpres_clear(w,mod);
}

int main(int argc, char **argv)
{
    if (argc==4 && !strcmp(argv[1],"dump")) {
        dump_chains(strtoul(argv[2],NULL,10),argv[3]);
        return 0;
    }
    if (argc!=7 && argc!=8) return 2;
    const char *method=argv[1];
    unsigned long bound=strtoul(argv[2],NULL,10);
    int reps=atoi(argv[6]);
    mpz_t n, raw_A, raw_x, factor, result;
    mpz_inits(n,raw_A,raw_x,factor,result,NULL);
    assert(reps>0 && !mpz_set_str(n,argv[3],10) && !mpz_set_str(raw_A,argv[4],10)
           && !mpz_set_str(raw_x,argv[5],10));
    set_verbose(-1);
    mpmod_t mod;
    assert(mpmod_init(mod,n,ECM_MOD_DEFAULT)==0);
    mpres_t A,x;
    mpres_init(A,mod); mpres_init(x,mod);
    mpres_set_z(A,raw_A,mod);
    size_t length=0;
    operation *ops=NULL;
    if (strcmp(method,"stock")) ops=load_tape(method,&length);
    size_t other_length=0;
    operation *other=NULL;
    if (argc==8) {
        assert(ops);
        other=load_tape(argv[7],&other_length);
    }
    for (int i=0; i<reps; i++) {
        /* ABBA cancels linear drift within a four-evaluation block. */
        int use_other=other && (i%4==1 || i%4==2);
        mpres_set_z(x,raw_x,mod);
        mpz_set_ui(factor,1);
        uint64_t wall=now(CLOCK_MONOTONIC), cpu=now(CLOCK_PROCESS_CPUTIME_ID);
        if (ops) {
            replay(factor,x,A,mod,use_other ? other : ops,use_other ? other_length : length);
        } else {
            double done=0;
            ecm_stage1(factor,x,A,mod,bound,&done,NULL,NULL,NULL);
        }
        cpu=now(CLOCK_PROCESS_CPUTIME_ID)-cpu;
        wall=now(CLOCK_MONOTONIC)-wall;
        mpres_get_z(result,x,mod);
        if (mpz_cmp_ui(factor,1)) mpz_set_ui(result,0);
        gmp_printf("%lu %lu %Zd %Zd\n",(unsigned long)cpu,(unsigned long)wall,factor,result);
    }
    free(other);
    free(ops);
    mpres_clear(x,mod); mpres_clear(A,mod); mpmod_clear(mod);
    mpz_clears(n,raw_A,raw_x,factor,result,NULL);
    return 0;
}
