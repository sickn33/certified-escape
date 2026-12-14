// Differentiate the two tanh layers on the whole box. Entries are real partials
// with respect to (x,z,s), then scaled to the three local coordinates.
void neural_jet(I X,I Z,I S,I scale[3],J& value,J& gx,J& gz,J& gn){
 N first[12],second[12];
 I H[3][3],back[12];
 auto rankone=[&](I coeff,I u[3]){
   for(int a=0;a<3;a++)for(int b=a;b<3;b++)
     H[a][b]=H[a][b]+coeff*u[a]*u[b];
 };
 for(int k=0;k<12;k++){
   double *p=wgt+3*k;
   first[k]=act({p[0]*X+p[1]*Z+p[2]*S+wgt[36+k],p[0],p[1],p[2]});
 }
 for(int j=0;j<12;j++){
    N z=layer(first,48+12*j,wgt[192+j]);
    N y=second[j]=act(z);
    I q=I(wgt[204+j])*(1-sq(y.v));
    I u[]={z.x,z.z,z.s};
    rankone(I(-2)*y.v*q,u);
    for(int k=0;k<12;k++)back[k]=back[k]+q*wgt[48+12*j+k];
 }
 for(int k=0;k<12;k++){
   I f=first[k].v,u[]={wgt[3*k],wgt[3*k+1],wgt[3*k+2]};
   rankone(back[k]*(-2)*f*(1-sq(f)),u);
 }
 N out=layer(second,204,wgt[216]);
 value=J(out.v);gx=J(out.x);gz=J(out.z);J gs(out.s),s(S);
 J* p[]={&gx,&gz,&gs};
 for(int k=0;k<3;k++){
   value.g[k]=p[k]->v*scale[k];
   for(int l=0;l<3;l++)p[l]->g[k]=H[min(k,l)][max(k,l)]*scale[k];
 }
 s.g[2]=scale[2];
 gn=gs*jsq(J(1)-s)/J(beta_mass);
}
