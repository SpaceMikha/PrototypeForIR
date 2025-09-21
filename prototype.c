/* =========================================================================
   Mikhael da Silva - Clase de IR Politecnico SDC / ETSE USC
   21/9/2025
   version 1.0

   Proyecto de un simulador de un sistema robótico: 
   Planifica rutas en un mapa 2D con obstáculos usando A*.

    Genera trayectorias suaves para cada articulación con polinomios quinticos.
    Simula un brazo de 6 grados de libertad con cinemática directa (DH) e inversa (Jacobiano).
    Controla cada articulación con un PID y estima posiciones con un filtro de Kalman.
    Incluye un planificador de tareas en tiempo real que simula distintos bucles (planta, sensores, control, trayectoria, logger).
    Sensores y actuadores son ficticios, pero imitan cómo funcionaría un robot real.

   Para compilar: gcc -O2 -std=c11 prototype.c -lm -o robot_mock
   ========================================================================= */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <time.h>
#include <stdint.h>
#include <stdbool.h>

/* ------------------------------ Utilidades ------------------------------ */

#define CLAMP(x, lo, hi) ((x) < (lo) ? (lo) : ((x) > (hi) ? (hi) : (x)))
#define DEG2RAD(x) ((x) * M_PI / 180.0)
#define RAD2DEG(x) ((x) * 180.0 / M_PI)
#define EPS 1e-9

static double randu(void) {
    return (double)rand() / (double)RAND_MAX;
}

/* ------------------------------ Bus interno ----------------------------- */

typedef enum {
    MSG_NONE=0,
    MSG_ROUTE_READY,
    MSG_TRAJ_READY,
    MSG_NEW_SETPOINT,
    MSG_CTRL_TICK,
    MSG_SENSOR_TICK,
    MSG_LOG
} MsgType;

typedef struct {
    MsgType type;
    double  t;            /* timestamp simulado */
    double  data[16];     /* payload genérico */
    int     n;
    char    note[64];
} Message;

#define BUS_CAP 1024
typedef struct {
    Message q[BUS_CAP];
    int head, tail, size;
} Bus;

static void bus_init(Bus *b){ memset(b,0,sizeof(*b)); }
static bool bus_push(Bus *b, Message m){
    if(b->size==BUS_CAP) return false;
    b->q[b->tail]=m; b->tail=(b->tail+1)%BUS_CAP; b->size++; return true;
}
static bool bus_pop(Bus *b, Message* m){
    if(b->size==0) return false;
    *m=b->q[b->head]; b->head=(b->head+1)%BUS_CAP; b->size--; return true;
}

/* ---------------------------- A* ruta 2D grid --------------------------- */

#define GRID_W 40
#define GRID_H 24
typedef struct { int x,y; } Cell;

typedef struct {
    int w,h;
    int occ[GRID_H][GRID_W]; /* 0 libre, 1 obstáculo */
} Grid;

typedef struct Node {
    int x,y;
    double g,h,f;
    int px,py;
    bool closed, open;
} Node;

static bool in_bounds(Grid* g,int x,int y){return x>=0&&y>=0&&x<g->w&&y<g->h;}
static double heur(Cell a, Cell b){ return hypot((double)(a.x-b.x),(double)(a.y-b.y)); }

static int cmp_nodes(const void* A, const void* B) {
    const Node* a=*(const Node**)A;
    const Node* b=*(const Node**)B;
    if(a->f<b->f) return -1; if(a->f>b->f) return 1; return 0;
}

typedef struct { Cell pts[GRID_W*GRID_H]; int n; } Path;

static bool astar(Grid* g, Cell s, Cell t, Path* out){
    Node nodes[GRID_H][GRID_W]; memset(nodes,0,sizeof(nodes));
    Node* open[GRID_W*GRID_H]; int on=0;
    for(int y=0;y<g->h;y++)for(int x=0;x<g->w;x++){
        nodes[y][x].x=x; nodes[y][x].y=y; nodes[y][x].g=DBL_MAX; nodes[y][x].h=0; nodes[y][x].f=DBL_MAX;
        nodes[y][x].px=-1; nodes[y][x].py=-1; nodes[y][x].closed=false; nodes[y][x].open=false;
    }
    Node* start=&nodes[s.y][s.x];
    start->g=0; start->h=heur(s,t); start->f=start->h; start->open=true; open[on++]=start;

    const int dirs[8][2]={{1,0},{-1,0},{0,1},{0,-1},{1,1},{1,-1},{-1,1},{-1,-1}};
    while(on>0){
        qsort(open,on,sizeof(Node*),cmp_nodes);
        Node* cur=open[0]; memmove(open,open+1,(--on)*sizeof(Node*));
        cur->open=false; cur->closed=true;
        if(cur->x==t.x && cur->y==t.y){
            /* reconstruir */
            out->n=0;
            for(Node* n=cur;n;n=(n->px>=0?&nodes[n->py][n->px]:NULL)){
                out->pts[out->n++] = (Cell){n->x,n->y};
                if(n->px<0) break;
            }
            /* invertir */
            for(int i=0;i<out->n/2;i++){ Cell c=out->pts[i]; out->pts[i]=out->pts[out->n-1-i]; out->pts[out->n-1-i]=c; }
            return true;
        }
        for(int k=0;k<8;k++){
            int nx=cur->x+dirs[k][0], ny=cur->y+dirs[k][1];
            if(!in_bounds(g,nx,ny) || g->occ[ny][nx]) continue;
            Node* nb=&nodes[ny][nx];
            if(nb->closed) continue;
            double step = (k<4?1.0:sqrt(2.0));
            double ng = cur->g + step;
            if(ng < nb->g - EPS){
                nb->g=ng; nb->h=heur((Cell){nx,ny},t); nb->f=nb->g+nb->h;
                nb->px=cur->x; nb->py=cur->y;
                if(!nb->open){ nb->open=true; open[on++]=nb; }
            }
        }
    }
    return false;
}

/* ---------------------- Trayectoria quintica por eje -------------------- */

typedef struct {
    /* coeficientes para q(t) = a0 + a1 t + a2 t^2 + a3 t^3 + a4 t^4 + a5 t^5 */
    double a[6];
    double T;
} Quintic;

static Quintic quintic_make(double q0,double dq0,double ddq0,
                            double qf,double dqf,double ddqf,double T){
    /* Resolver sistema estándar de condiciones frontera */
    Quintic s; s.T=T;
    double T2=T*T, T3=T2*T, T4=T3*T, T5=T4*T;
    double a0=q0;
    double a1=dq0;
    double a2=0.5*ddq0;
    double M[3][3] = {
        {   T3,     T4,      T5},
        { 3*T2,   4*T3,    5*T4},
        { 6*T,   12*T2,   20*T3}
    };
    double b[3] = {
        qf - (a0 + a1*T + a2*T2),
        dqf - (a1 + 2*a2*T),
        ddqf - (2*a2)
    };
    /* Resolver 3x3 por Cramer o Gauss (Gauss simple) */
    double A[3][4] = {
        {M[0][0],M[0][1],M[0][2],b[0]},
        {M[1][0],M[1][1],M[1][2],b[1]},
        {M[2][0],M[2][1],M[2][2],b[2]}
    };
    for(int i=0;i<3;i++){
        /* pivoteo parcial */
        int piv=i;
        for(int r=i+1;r<3;r++) if(fabs(A[r][i])>fabs(A[piv][i])) piv=r;
        if(piv!=i){ for(int c=i;c<4;c++){ double tmp=A[i][c]; A[i][c]=A[piv][c]; A[piv][c]=tmp; } }
        double diag=A[i][i];
        if(fabs(diag)<EPS) diag=EPS;
        for(int c=i;c<4;c++) A[i][c]/=diag;
        for(int r=0;r<3;r++){
            if(r==i) continue;
            double f=A[r][i];
            for(int c=i;c<4;c++) A[r][c]-=f*A[i][c];
        }
    }
    double a3=A[0][3], a4=A[1][3], a5=A[2][3];

    s.a[0]=a0; s.a[1]=a1; s.a[2]=a2; s.a[3]=a3; s.a[4]=a4; s.a[5]=a5;
    return s;
}

static void quintic_eval(const Quintic* s, double t, double* q, double* dq, double* ddq){
    if(t<0) t=0; if(t> s->T) t=s->T;
    double t2=t*t, t3=t2*t, t4=t3*t, t5=t4*t;
    *q = s->a[0] + s->a[1]*t + s->a[2]*t2 + s->a[3]*t3 + s->a[4]*t4 + s->a[5]*t5;
    *dq= s->a[1] + 2*s->a[2]*t + 3*s->a[3]*t2 + 4*s->a[4]*t3 + 5*s->a[5]*t4;
    *ddq=2*s->a[2] + 6*s->a[3]*t + 12*s->a[4]*t2 + 20*s->a[5]*t3;
}

/* --------------------------- Cinemática DH 6DOF ------------------------- */

typedef struct {
    double a, alpha, d, theta; /* parámetros DH clásicos */
    bool   revolute;           /* true: theta variable; false: d variable (prismática) */
} DH;

typedef struct {
    DH link[6];
} Arm6;

typedef struct { double m[4][4]; } Mat4;

static Mat4 mat4_mul(Mat4 A, Mat4 B){
    Mat4 C={0};
    for(int i=0;i<4;i++) for(int j=0;j<4;j++){
        for(int k=0;k<4;k++) C.m[i][j]+=A.m[i][k]*B.m[k][j];
    }
    return C;
}

static Mat4 mat4_T(DH l){
    double ct=cos(l.theta), st=sin(l.theta);
    double ca=cos(l.alpha), sa=sin(l.alpha);
    Mat4 T = {{
        { ct, -st*ca,  st*sa, l.a*ct },
        { st,  ct*ca, -ct*sa, l.a*st },
        {  0,     sa,     ca,    l.d  },
        {  0,      0,      0,     1   }
    }};
    return T;
}

static Mat4 arm_fk(Arm6* arm){
    Mat4 T = {{{1,0,0,0},{0,1,0,0},{0,0,1,0},{0,0,0,1}}};
    for(int i=0;i<6;i++) T=mat4_mul(T, mat4_T(arm->link[i]));
    return T;
}

/* Jacobiano geométrico por diferencia finita */
static void arm_jacobian_numeric(Arm6* arm, double q[6], double J[6][6]){
    double h=1e-6;
    /* Pose base */
    for(int i=0;i<6;i++){
        if(arm->link[i].revolute) arm->link[i].theta = q[i];
        else arm->link[i].d = q[i];
    }
    Mat4 T0=arm_fk(arm);
    double p0[3] = { T0.m[0][3], T0.m[1][3], T0.m[2][3] };

    for(int j=0;j<6;j++){
        double qh[6]; memcpy(qh,q,6*sizeof(double));
        qh[j]+=h;
        for(int i=0;i<6;i++){
            if(arm->link[i].revolute) arm->link[i].theta = qh[i];
            else arm->link[i].d = qh[i];
        }
        Mat4 Th=arm_fk(arm);
        double ph[3] = { Th.m[0][3], Th.m[1][3], Th.m[2][3] };

        /* derivada pos */
        J[0][j]=(ph[0]-p0[0])/h;
        J[1][j]=(ph[1]-p0[1])/h;
        J[2][j]=(ph[2]-p0[2])/h;

        /* orientación: aproximamos con vectores z del efector (diferencia) -> simplificado */
        double r0z[3]={T0.m[0][2],T0.m[1][2],T0.m[2][2]};
        double rhz[3]={Th.m[0][2],Th.m[1][2],Th.m[2][2]};
        J[3][j]=(rhz[0]-r0z[0])/h;
        J[4][j]=(rhz[1]-r0z[1])/h;
        J[5][j]=(rhz[2]-r0z[2])/h;
    }
    /* restaurar q */
    for(int i=0;i<6;i++){
        if(arm->link[i].revolute) arm->link[i].theta = q[i];
        else arm->link[i].d = q[i];
    }
}

/* IK numérica por Jacobiano traspuesto: q_{k+1} = q_k + alpha * J^T * e */
static void arm_ik_jt(Arm6* arm, double q[6], const double target_pos[3]){
    /* calcular error pos */
    for(int i=0;i<6;i++){
        if(arm->link[i].revolute) arm->link[i].theta = q[i];
        else arm->link[i].d = q[i];
    }
    Mat4 T=arm_fk(arm);
    double p[3]={T.m[0][3],T.m[1][3],T.m[2][3]};
    double e[3] = { target_pos[0]-p[0], target_pos[1]-p[1], target_pos[2]-p[2] };

    double J[6][6]; arm_jacobian_numeric(arm,q,J);
    double alpha=0.5; /* paso */
    for(int i=0;i<6;i++){
        double upd=0;
        for(int k=0;k<3;k++) upd += J[k][i]*e[k]; /* J^T * e (solo parte pos) */
        q[i]+= alpha*upd;
    }
}

/* ------------------------------ PID 6 DOF ------------------------------- */

typedef struct {
    double kp, ki, kd;
    double iacc, prev_e;
    double u_min, u_max;
} PID;

static void pid_init(PID* p, double kp,double ki,double kd,double umin,double umax){
    p->kp=kp; p->ki=ki; p->kd=kd; p->iacc=0; p->prev_e=0; p->u_min=umin; p->u_max=umax;
}
static double pid_step(PID* p, double e, double dt){
    p->iacc += e*dt;
    double de = (e - p->prev_e)/dt;
    p->prev_e=e;
    double u = p->kp*e + p->ki*p->iacc + p->kd*de;
    return CLAMP(u, p->u_min, p->u_max);
}

/* ---------------------------- EKF simplificado -------------------------- */
/* Modelo por articulación: estado x=[q, dq], entrada u=torque (no usado en mock)
   x_{k+1} = [ q + dq*dt ; dq ] + ruido
   z = q + ruido
*/

typedef struct {
    double x[2];   /* q, dq */
    double P[2][2];
    double Q[2][2];
    double R;
} EKF;

static void ekf_init(EKF* k, double q0){
    k->x[0]=q0; k->x[1]=0;
    k->P[0][0]=1e-3; k->P[0][1]=0; k->P[1][0]=0; k->P[1][1]=1e-2;
    k->Q[0][0]=1e-6; k->Q[0][1]=0; k->Q[1][0]=0; k->Q[1][1]=1e-5;
    k->R=1e-4;
}
static void ekf_predict(EKF* k, double dt){
    /* x = F x */
    double q = k->x[0], dq = k->x[1];
    double qn = q + dq*dt;
    double dqn= dq;
    /* F */
    double F[2][2]={{1,dt},{0,1}};
    /* P = F P F^T + Q */
    double Pn00= F[0][0]*k->P[0][0] + F[0][1]*k->P[1][0];
    double Pn01= F[0][0]*k->P[0][1] + F[0][1]*k->P[1][1];
    double Pn10= F[1][0]*k->P[0][0] + F[1][1]*k->P[1][0];
    double Pn11= F[1][0]*k->P[0][1] + F[1][1]*k->P[1][1];
    /* Pn = [Pn] * F^T */
    double P00 = Pn00*F[0][0] + Pn01*F[0][1] + k->Q[0][0];
    double P01 = Pn00*F[1][0] + Pn01*F[1][1] + k->Q[0][1];
    double P10 = Pn10*F[0][0] + Pn11*F[0][1] + k->Q[1][0];
    double P11 = Pn10*F[1][0] + Pn11*F[1][1] + k->Q[1][1];

    k->x[0]=qn; k->x[1]=dqn;
    k->P[0][0]=P00; k->P[0][1]=P01; k->P[1][0]=P10; k->P[1][1]=P11;
}
static void ekf_update(EKF* k, double z){
    /* H=[1 0] */
    double y = z - k->x[0];
    double S = k->P[0][0] + k->R;
    double K0 = k->P[0][0]/S;
    double K1 = k->P[1][0]/S;
    k->x[0] += K0*y;
    k->x[1] += K1*y;
    double P00 = (1-K0)*k->P[0][0];
    double P01 = (1-K0)*k->P[0][1];
    double P10 = -K1*k->P[0][0] + k->P[1][0];
    double P11 = -K1*k->P[0][1] + k->P[1][1];
    k->P[0][0]=P00; k->P[0][1]=P01; k->P[1][0]=P10; k->P[1][1]=P11;
}

/* ----------------------- Sensores y actuadores mock --------------------- */

typedef struct {
    double q_true[6];    /* posición real planta simulada */
    double dq_true[6];
    double torque_cmd[6];  /* salida del PID */
} Plant;

typedef struct {
    double q_enc_noise_std;
    double imu_yaw; /* ejemplo simple */
} Sensors;

static void sensors_read(const Plant* pl, Sensors* s, double q_meas[6]){
    for(int i=0;i<6;i++){
        double n = s->q_enc_noise_std*(randu()*2-1);
        q_meas[i] = pl->q_true[i] + n;
    }
    s->imu_yaw = atan2(pl->q_true[1], pl->q_true[0]); /* sin sentido físico: demo */
}

static void plant_step(Plant* pl, double dt){
    /* Planta muy simplificada: dq += torque_cmd*dt, q += dq*dt, con rozamiento */
    for(int i=0;i<6;i++){
        double damp=0.1;
        pl->dq_true[i] += (pl->torque_cmd[i] - damp*pl->dq_true[i]) * dt;
        pl->q_true[i]  += pl->dq_true[i]*dt;
        /* límites físicos de ejemplo */
        pl->q_true[i] = CLAMP(pl->q_true[i], DEG2RAD(-170), DEG2RAD(170));
    }
}

/* ---------------------------- Planificador RT --------------------------- */

typedef void (*TaskFn)(double t, double dt, void* ctx);

typedef struct {
    const char* name;
    double period;
    double last_t;
    TaskFn fn;
    void* ctx;
} Task;

#define MAX_TASKS 16
typedef struct {
    Task tasks[MAX_TASKS];
    int n;
    double t;   /* tiempo simulado */
    double dt;  /* paso base */
} Scheduler;

static void sched_init(Scheduler* s,double dt){ memset(s,0,sizeof(*s)); s->dt=dt; s->t=0; }
static void sched_add(Scheduler* s,const char* name,double period,TaskFn fn,void* ctx){
    s->tasks[s->n++] = (Task){name,period,0.0,fn,ctx};
}
static void sched_step(Scheduler* s){
    s->t += s->dt;
    for(int i=0;i<s->n;i++){
        Task* t=&s->tasks[i];
        if(s->t - t->last_t + 1e-12 >= t->period){
            t->fn(s->t, s->dt, t->ctx);
            t->last_t = s->t;
        }
    }
}

/* ------------------------------ Contexto App ---------------------------- */

typedef struct {
    Bus bus;
    Grid grid;
    Path path;
    int  path_idx;
    Quintic traj[6];   /* trayectoria por articulación */
    double traj_T;
    Arm6 arm;
    PID pid[6];
    EKF ekf[6];
    Plant plant;
    Sensors sens;
    double q_sp[6];     /* setpoint actual por articulación */
    double q_meas[6];   /* medición encoder */
    double q_est[6];    /* estado estimado por EKF (posición) */
} App;

/* ----------------------- Tareas del sistema (RT) ------------------------ */

static void task_sensors(double t, double dt, void* ctx){
    App* A=(App*)ctx;
    sensors_read(&A->plant, &A->sens, A->q_meas);
    for(int i=0;i<6;i++){
        ekf_predict(&A->ekf[i], dt);
        ekf_update(&A->ekf[i], A->q_meas[i]);
        A->q_est[i]=A->ekf[i].x[0];
    }
    Message m={.type=MSG_SENSOR_TICK,.t=t};
    bus_push(&A->bus,m);
}

static void task_controller(double t, double dt, void* ctx){
    App* A=(App*)ctx;
    /* Seguimiento de referencia */
    for(int i=0;i<6;i++){
        double e = A->q_sp[i] - A->q_est[i];
        double u = pid_step(&A->pid[i], e, dt);
        A->plant.torque_cmd[i]=u;
    }
    Message m={.type=MSG_CTRL_TICK,.t=t};
    bus_push(&A->bus,m);
}

static void task_plant(double t, double dt, void* ctx){
    App* A=(App*)ctx;
    plant_step(&A->plant, dt);
    (void)t;
}

static void task_logger(double t, double dt, void* ctx){
    App* A=(App*)ctx; (void)dt;
    if(fmod(t,0.5)<A->dt+1e-9){
        printf("[t=%.2f] q_est(deg)[0..2]=[%.2f, %.2f, %.2f]  sp(deg)[%.2f]\n",
               t, RAD2DEG(A->q_est[0]), RAD2DEG(A->q_est[1]), RAD2DEG(A->q_est[2]),
               RAD2DEG(A->q_sp[0]));
    }
}

/* Avanzar setpoint según trayectoria quintica en un horizonte común */
static void task_trajectory(double t, double dt, void* ctx){
    App* A=(App*)ctx; (void)dt;
    static double tau=0.0;
    tau += A->dt;
    for(int i=0;i<6;i++){
        double q,dq,ddq;
        quintic_eval(&A->traj[i], tau, &q,&dq,&ddq);
        A->q_sp[i]=q;
    }
    if(tau>=A->traj_T){
        /* congelar al final */
        tau=A->traj_T;
    }
}

/* Avanzar waypoint de ruta y proyectarlo a un objetivo cartesiano grosero.
   Para el mock: mapear celda [x,y] a objetivo en espacio de trabajo (x,y,z) */
static void task_route_follow(double t, double dt, void* ctx){
    App* A=(App*)ctx; (void)dt;
    if(A->path_idx < A->path.n){
        Cell c = A->path.pts[A->path_idx];
        /* Objetivo cartesiano simple */
        double target[3] = { 0.2*c.x, 0.2*c.y, 0.3 + 0.01*A->path_idx };
        /* Generar una corrección suave de articulaciones via IK JT */
        double qtmp[6]; memcpy(qtmp,A->q_sp,6*sizeof(double));
        for(int k=0;k<5;k++) arm_ik_jt(&A->arm,qtmp,target);
        /* Regenerar trayectorias locales cortas hacia qtmp */
        double T = 1.0; A->traj_T=T;
        for(int i=0;i<6;i++){
            A->traj[i]=quintic_make(A->q_sp[i],0,0, qtmp[i],0,0, T);
        }
        A->path_idx++;
        Message m={.type=MSG_NEW_SETPOINT,.t=t}; snprintf(m.note,64,"waypoint %d",A->path_idx); bus_push(&A->bus,m);
    }
}

/* ------------------------------ Inicialización -------------------------- */

static void grid_example(Grid* g){
    g->w=GRID_W; g->h=GRID_H; memset(g->occ,0,sizeof(g->occ));
    /* Obstáculos aleatorios reproducibles */
    for(int i=0;i<g->h;i++){
        for(int j=0;j<g->w;j++){
            if((i==2 && j<GRID_W-5) || (j==10 && i>5) || (i==15 && j>5 && j<30))
                g->occ[i][j]=1;
        }
    }
}

static void arm_example(Arm6* arm){
    /* Parámetros DH ficticios de un brazo 6R tipo industrial */
    double a[6]    ={0.0, 0.35, 0.1, 0.0, 0.0, 0.0};
    double alpha[6]={M_PI/2, 0.0, M_PI/2, -M_PI/2, M_PI/2, 0.0};
    double d[6]    ={0.4, 0.0, 0.0, 0.38, 0.0, 0.1};
    double th0[6]  ={0,0,0,0,0,0};
    for(int i=0;i<6;i++){
        arm->link[i].a=a[i];
        arm->link[i].alpha=alpha[i];
        arm->link[i].d=d[i];
        arm->link[i].theta=th0[i];
        arm->link[i].revolute=true;
    }
}

static void app_init(App* A){
    srand(42);
    bus_init(&A->bus);
    grid_example(&A->grid);

    /* Ruta con A* de s a t */
    Cell s={1,1}, t={35,20};
    if(!astar(&A->grid,s,t,&A->path)){
        fprintf(stderr,"No se encontró ruta\n");
        exit(1);
    }
    A->path_idx=0;

    /* Brazo y control */
    arm_example(&A->arm);
    for(int i=0;i<6;i++){
        pid_init(&A->pid[i], 60.0, 10.0, 2.0, -10.0, 10.0);
        ekf_init(&A->ekf[i], 0.0);
        A->plant.q_true[i]=0; A->plant.dq_true[i]=0; A->plant.torque_cmd[i]=0;
        A->q_sp[i]=0; A->q_meas[i]=0; A->q_est[i]=0;
        A->sens.q_enc_noise_std=DEG2RAD(0.05);
    }

    /* Trayectoria inicial a una postura razonable */
    double q_goal[6]={ DEG2RAD(20), DEG2RAD(30), DEG2RAD(-15), DEG2RAD(10), DEG2RAD(0), DEG2RAD(0)};
    A->traj_T=2.5;
    for(int i=0;i<6;i++)
        A->traj[i]=quintic_make(A->q_sp[i],0,0,q_goal[i],0,0,A->traj_T);
}

/* ------------------------------- Programa -------------------------------- */

int main(void){
    App app; memset(&app,0,sizeof(app));
    app_init(&app);

    Scheduler sch; sched_init(&sch, 0.0025); /* 400 Hz base */
    /* 1 kHz sensorización sería típico; en mock usamos 400/200/100 Hz etc. */
    sched_add(&sch,"plant",      0.0025, task_plant, &app);        /* 400 Hz */
    sched_add(&sch,"sensors",    0.0050, task_sensors, &app);      /* 200 Hz */
    sched_add(&sch,"controller", 0.0050, task_controller, &app);   /* 200 Hz */
    sched_add(&sch,"trajectory", 0.0025, task_trajectory, &app);   /* 400 Hz */
    sched_add(&sch,"route_fol",  1.0000, task_route_follow, &app); /* 1 Hz   */
    sched_add(&sch,"logger",     0.0500, task_logger, &app);       /* 20 Hz  */

    printf("Inicio simulación mock robótica. Pasos ~ %.1fs, dt=%.4fs\n", 20.0, sch.dt);
    double T_end=20.0; /* duración simulación */
    while(sch.t < T_end) sched_step(&sch);

    /* Informe final */
    Mat4 Tend = arm_fk(&app.arm);
    printf("\nFin. Pose efector (matriz 4x4):\n");
    for(int i=0;i<4;i++){
        printf("  ");
        for(int j=0;j<4;j++) printf("%8.4f ", Tend.m[i][j]);
        printf("\n");
    }
    printf("q_est final (deg): ");
    for(int i=0;i<6;i++) printf("%.1f ", RAD2DEG(app.q_est[i])); printf("\n");

    return 0;
}
