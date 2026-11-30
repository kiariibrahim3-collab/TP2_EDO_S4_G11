// TP2 - EDO : Euler, Heun et RK4 - Groupe 11 (S4)
// Executer depuis le dossier contenant les deux fichiers Scilab :
//     exec("TP_02_Application_Etudiant.sce",-1)
clear; clc;
chdir(get_absolute_file_path("TP_02_Application_Etudiant.sce"));
exec("TP_02_Outils_EDO.sci",-1);

// Facteur R(z) pour y'=lambda*y, z=lambda*h (sert au diagnostic de stabilite)
function R = facteur_ampli(z,methode)
    select methode
    case "euler" then
        R=1+z;
    case "heun" then
        R=1+z+z.^2/2;
    case "rk4" then
        R=1+z+z.^2/2+z.^3/6+z.^4/24;
    else
        error("Methode inconnue");
    end
endfunction


noms=["euler","heun","rk4"];          // methode_id : 1=euler, 2=heun, 3=rk4
cout_pas=[1 2 4];                      // evaluations de f par pas
graphique=(getscilabmode()<>"NWNI");   // pas de figures en mode sans graphique

csvWrite([1;2;3],"TP2_methodes.csv",";",".","%d", ..
    "methode_id (1=euler, 2=heun, 3=rk4)");

// =====================================================================
// PARTIE A - Controles (Q1, Q2)
// =====================================================================
mprintf("\n===== Q1 : un pas pour y''=-2y, y0=1, h=0,1 =====\n");
function z=f_q1(t,y)
    z=-2*y;
endfunction
attendu=[0.8 0.82 0.8187333333333333];
for m=1:3
    [t,y,c]=integrer_edo(f_q1,0,0.1,1,1,noms(m));
    ecart=abs(y(2)-attendu(m));
    if ecart>1d-12 then error("Q1 echoue pour "+noms(m)); end
    mprintf("%-6s y1=%.12f  attendu=%.12f  |y1-exp(-0,2)|=%.3e  evaluations=%d\n", ..
        noms(m),y(2),attendu(m),abs(y(2)-exp(-0.2)),c);
end

mprintf("\n===== Q2 : y''=1, y(0)=2 sur [0,1], N=10 =====\n");
function z=f_const(t,y)
    z=1;
endfunction
for m=1:3
    [t,y,c]=integrer_edo(f_const,0,1,2,10,noms(m));
    ok=(max(abs(y-(2+t)))<=1d-12) & (t(1)==0) & (abs(t($)-1)<1d-15) ..
        & (size(y,"*")==11) & (c==10*cout_pas(m));
    if ~ok then error("Q2 echoue pour "+noms(m)); end
    mprintf("%-6s ecart max=%.1e  t0=%g  tN=%g  longueur=%d  cout=%d : OK\n", ..
        noms(m),max(abs(y-(2+t))),t(1),t($),size(y,"*"),c);
end

mprintf("\n===== Q2 bis : controle du temps, y''=t, y(0)=0, h=0,2 =====\n");
function z=f_temps(t,y)
    z=t;
endfunction
attendu_t=[0 0.02 0.02];
for m=1:3
    [t,y,c]=integrer_edo(f_temps,0,0.2,0,1,noms(m));
    if abs(y(2)-attendu_t(m))>1d-12 then error("Test du temps echoue : "+noms(m)); end
    mprintf("%-6s y1=%.4f (attendu %.4f) : OK\n",noms(m),y(2),attendu_t(m));
end

// =====================================================================
// PARTIE B - Convergence et cout (Q3, Q4, Q5) sur y''=-15y
// =====================================================================
lambda=-15;
function z=f_decay(t,y)
    z=lambda*y;
endfunction
function z=yex(t)
    z=exp(lambda*t);
endfunction

Ns=[5 10 20 40 80];
nN=size(Ns,"*");
resultats=[];
Etab=zeros(3,nN); Rtab=Etab;
for m=1:3
    E=zeros(1,nN); cout=E; absR=E; stable=E;
    for j=1:nN
        [t,y,c]=integrer_edo(f_decay,0,1,1,Ns(j),noms(m));
        E(j)=max(abs(y-yex(t)));
        cout(j)=c;
        absR(j)=abs(facteur_ampli(lambda/Ns(j),noms(m)));
        stable(j)=bool2s(absR(j)<1);
    end
    Etab(m,:)=E; Rtab(m,:)=absR;
    for j=1:nN
        p=%nan; interp=0;
        if j<nN then
            p=ordre_edo(E(j),E(j+1));
            // ordre exploitable seulement si les deux calculs sont stables
            // et si l'erreur reste nettement au-dessus de l'arrondi
            if stable(j)==1 & stable(j+1)==1 & E(j+1)>1d-12 then interp=1; end
        end
        resultats=[resultats; m Ns(j) 1/Ns(j) E(j) cout(j) p stable(j) interp];
    end
end
csvWrite(resultats,"TP2_convergence.csv",";",".","%.12e", ..
    "methode_id;N;h;Emax;nfev;p_vers_ligne_suivante;stable(1=oui);ordre_interpretable(1=oui)");

mprintf("\n===== Q3 : convergence sur y''=-15y =====\n");
for m=1:3
    mprintf("--- %s ---\n",noms(m));
    mprintf("   N        h          E_N        p     stable  interpretable\n");
    for j=1:nN
        r=resultats((m-1)*nN+j,:);
        mprintf("%4d  %9.6f  %11.4e  %7.3f    %d         %d\n", ..
            r(2),r(3),r(4),r(6),r(7),r(8));
    end
end

mprintf("\n===== Q5 : budget egal de 400 evaluations =====\n");
Nbudget=[400 200 100];
budget=[];
for m=1:3
    [t,y,c]=integrer_edo(f_decay,0,1,1,Nbudget(m),noms(m));
    Eb=max(abs(y-yex(t)));
    budget=[budget; m Nbudget(m) c Eb];
    mprintf("%-6s N=%3d  evaluations=%d  Emax=%.4e\n",noms(m),Nbudget(m),c,Eb);
end

// =====================================================================
// PARTIE C - Stabilite (Q6, Q7)
// =====================================================================
mprintf("\n===== Q6 : facteurs R(z) pour y''=-15y =====\n");
for hh=[0.2 0.1]
    z=lambda*hh;
    mprintf("h=%.1f  z=%.1f :",hh,z);
    for m=1:3
        R=facteur_ampli(z,noms(m));
        if abs(R)<1 then etat="amorti"; else etat="AMPLIFIE"; end
        mprintf("  %s R=%.4f (%s)",noms(m),R,etat);
    end
    mprintf("\n");
end

mprintf("\n===== Q7 : Euler sur y''=-10y, y(0)=1, [0,1] =====\n");
function z=f_q7(t,y)
    z=-10*y;
endfunction
for N7=[4 8]   // h=0,25 (sujet) puis h=0,125 (pas propose)
    h7=1/N7;
    [t,y,c]=integrer_edo(f_q7,0,1,1,N7,"euler");
    mprintf("h=%.4f  R=%.3f  y(1)=%.4e  Emax=%.4e\n",h7,1-10*h7,y($),max(abs(y-exp(-10*t))));
end

// =====================================================================
// PARTIE D - Application thermique (Q8, Q9, Q10)
// =====================================================================
Cth=1000; H=10; P=100; Ta=20; theta0=20;     // J/K, W/K, W, degC, degC
function z=f_therm(t,theta)
    z=(P-H*(theta-Ta))/Cth;                  // en K/s
endfunction
function theta=theta_ref(t,Hval)
    eq=Ta+P/Hval;
    theta=eq+(theta0-eq)*exp(-Hval*t/Cth);
endfunction

mprintf("\n===== Q8 =====\n");
mprintf("theta_inf = %g degC   tau = %g s\n",Ta+P/H,Cth/H);

mprintf("\n===== Q9 : horizon 1000 s =====\n");
therm=[];
for N9=[100 10 4]
    h9=1000/N9; z9=-H*h9/Cth;
    for m=1:3
        [t,th,c]=integrer_edo(f_therm,0,1000,theta0,N9,noms(m));
        E9=max(abs(th-theta_ref(t,H)));
        R9=facteur_ampli(z9,noms(m));
        therm=[therm; m N9 h9 z9 R9 E9 c];
        mprintf("N=%3d h=%5g s z=%5.2f %-6s R=%7.4f  Emax=%.4e degC  cout=%d\n", ..
            N9,h9,z9,noms(m),R9,E9,c);
    end
end

mprintf("\n===== Q10 : sensibilite a H (solution de reference) =====\n");
tq=[0 100 500 1000];
sens=[];
for Hv=[8 12]
    d=theta_ref(tq,Hv)-theta_ref(tq,H);
    sens=[sens; Hv d max(abs(d))];
    mprintf("H=%2d W/K : ecarts = %8.4f %8.4f %8.4f %8.4f  max=%.4f degC\n",Hv,d(1),d(2),d(3),d(4),max(abs(d)));
end

// =====================================================================
// FIGURES
// =====================================================================
if graphique then
    // Figure 1 : erreur en fonction du pas (echelle log-log)
    f1=scf(1); clf(f1); f1.figure_size=[800 600];
    hN=1 ./Ns; coul=["b","r","g"];
    for m=1:3
        s=find(Rtab(m,:)<1);
        plot(hN(s),Etab(m,s),coul(m)+"-o");
    end
    ins=[]; Eins=[];
    for m=1:3
        s=find(Rtab(m,:)>=1);
        ins=[ins hN(s)]; Eins=[Eins Etab(m,s)];
    end
    plot(ins,Eins,"kx");
    a=gca(); a.log_flags="ll"; a.data_bounds=[1d-2,1d-6;0.3,1d3];
    xtitle("y''=-15y : erreur maximale aux noeuds","pas h (adimensionne)","E_N");
    legend(["Euler","Heun","RK4","calcul instable (|R|>=1)"],4);
    xs2png(f1,"TP2_fig1_convergence.png");

    // Figure 2 : trajectoires pour h=0,2 et h=0,1
    f2=scf(2); clf(f2); f2.figure_size=[1000 450];
    pas=[0.2 0.1];
    for i=1:2
        subplot(1,2,i);
        Ni=round(1/pas(i));
        for m=1:3
            [t,y,c]=integrer_edo(f_decay,0,1,1,Ni,noms(m));
            plot(t,y,coul(m)+"-o");
        end
        tf=linspace(0,1,200);
        plot(tf,yex(tf),"k-");
        xtitle("h="+string(pas(i))+" (z="+string(lambda*pas(i))+")","t (adimensionne)","y");
        legend(["Euler","Heun","RK4","exacte"],2);
    end
    xs2png(f2,"TP2_fig2_stabilite.png");

end
mprintf("\nFin : CSV (et figures) ecrits dans %s\n",pwd());
