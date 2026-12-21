#include <iostream>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <fstream>
#include <sstream>
#include <cmath>
#include <algorithm>
using namespace std;


//-------- utility ------//
void getBaseName(string &in,string &out,char slash,char dot)
{
	int i,j;
	int len=(int)in.length();
	for(i=len-1;i>=0;i--)
	{
		if(in[i]==slash)break;
	}
	i++;
	for(j=len-1;j>=0;j--)
	{
		if(in[j]==dot)break;
	}
	if(j==-1)j=len;
	out=in.substr(i,j-i);
}
void getRootName(string &in,string &out,char slash)
{
	int i;
	int len=(int)in.length();
	for(i=len-1;i>=0;i--)
	{
		if(in[i]==slash)break;
	}
	if(i<=0)out=".";
	else out=in.substr(0,i);
}

//--------- Parse_Str_Str --------//
int Parse_Str_Str(string &in,vector <string> &out, char separator)
{
	istringstream www(in);
	out.clear();
	int count=0;
	for(;;)
	{
		string buf;
		if(!getline(www,buf,separator))break;
		out.push_back(buf);
		count++;
	}
	return count;
}
//--------- Parse_Str_Str (automatic) --------//
int Parse_Str_Str(string &in,vector <string> &out)
{
	istringstream www(in);
	out.clear();
	int count=0;
	for(;;)
	{
		string buf;
		if(! (www>>buf) )break;
		out.push_back(buf);
		count++;
	}
	return count;
}

//------- int to string --------//
template <typename T>
string NumberToString( T Number )
{
	ostringstream ss;
	ss << Number;
	return ss.str();
}


//---------- dynamic programming ----------//
int WWW_Advance_Align_Dyna_Prog_Double(int n1,int n2,const vector<double> &score,
								   double GAP_OPEN1,double GAP_EXT1,double GAP_OPEN2,double GAP_EXT2,
								   double GAP_HEAD1,double GAP_TAIL1,double GAP_HEAD2,double GAP_TAIL2,
								   vector<pair<int,int> > & alignment,double &ali_sco)
{
	int i,j;
	//input
	int m = n1 + 1;  // +1 to account for the extra row,col in
	int n = n2 + 1;  // the DP matrices corresponding to gaps
	int DP_maximal=n;
	int IN_maximal=n2;
	//const value
	const int _H_  = 0;
	const int _S_  = 1;
	const int _V_  = 2;

	//create D and M
	vector <int> D[3];      // the path (directions) matrix
	vector <double> M[3];   // the current scores (values) matrix
	//resize(m,n)
	for (i = 0; i < 3; ++i) 
	{
		D[i].resize(m*n);
		M[i].resize(m*n);
	}
	//init()
	double WS_MIN=-1000000;
	D[_S_][0*DP_maximal+ 0] = -1;
	D[_H_][0*DP_maximal+ 0] = -1;
	D[_V_][0*DP_maximal+ 0] = -1;
	M[_S_][0*DP_maximal+ 0] = 0;
	M[_H_][0*DP_maximal+ 0] = WS_MIN;
	M[_V_][0*DP_maximal+ 0] = WS_MIN;
	for (i = 1; i < m; i++) 
	{
		D[_S_][i*DP_maximal+ 0] = _V_;
		D[_H_][i*DP_maximal+ 0] = _V_;
		D[_V_][i*DP_maximal+ 0] = _V_;
		M[_S_][i*DP_maximal+ 0] = WS_MIN;
		M[_H_][i*DP_maximal+ 0] = WS_MIN;
		M[_V_][i*DP_maximal+ 0] = i*GAP_HEAD1; //-(Params::GAP_OPEN + (i-1)*Params::GAP_EXT);
	}
	for (j = 1; j < n; j++) 
	{
		D[_S_][0*DP_maximal+ j] = _H_;
		D[_H_][0*DP_maximal+ j] = _H_;
		D[_V_][0*DP_maximal+ j] = _H_;
		M[_S_][0*DP_maximal+ j] = WS_MIN;
		M[_H_][0*DP_maximal+ j] = j*GAP_HEAD2; //-(Params::GAP_OPEN + (j-1)*Params::GAP_EXT);
		M[_V_][0*DP_maximal+ j] = WS_MIN;
	}
	//fill(firstSeq, secondSeq, distFunc);
	double gap_open;
	double gap_ext;
	double v1,v2,v3;
	double dist;
	for (i = 1; i < m; i++) 
	{
		for (j = 1; j < n; j++) 
		{
			//condition upper
			if(j==n-1)
			{
				gap_open=GAP_TAIL1;
				gap_ext=GAP_TAIL1;
			}
			else
			{
				gap_open=GAP_OPEN1;
				gap_ext=GAP_EXT1;
			}
			v1 = M[_V_][(i-1)*DP_maximal+ j] + gap_ext;
			v2 = M[_S_][(i-1)*DP_maximal+ j] + gap_open;
			v3 = M[_H_][(i-1)*DP_maximal+ j] + gap_open;
			M[_V_][i*DP_maximal+ j] = std::max(v1, std::max(v2, v3));
			if (M[_V_][i*DP_maximal+ j] == v1) D[_V_][i*DP_maximal+ j] = _V_;
			else if(M[_V_][i*DP_maximal+ j] == v2) D[_V_][i*DP_maximal+ j] = _S_;
			else D[_V_][i*DP_maximal+ j] = _H_;
			//condition left
			if(i==m-1)
			{
				gap_open=GAP_TAIL2;
				gap_ext=GAP_TAIL2;
			}
			else
			{
				gap_open=GAP_OPEN2;
				gap_ext=GAP_EXT2;
			}
			v1 = M[_H_][i*DP_maximal+ j-1] + gap_ext;
			v2 = M[_S_][i*DP_maximal+ j-1] + gap_open;
			v3 = M[_V_][i*DP_maximal+ j-1] + gap_open;
			M[_H_][i*DP_maximal+ j] = std::max(v1, std::max(v2, v3));
			if (M[_H_][i*DP_maximal+ j] == v1) D[_H_][i*DP_maximal+ j] = _H_;
			else if(M[_H_][i*DP_maximal+ j] == v2) D[_H_][i*DP_maximal+ j] = _S_;
			else D[_H_][i*DP_maximal+ j] = _V_;
			//condition diag
			dist = score.at((i-1)*IN_maximal+ j-1);  //Params::K - distFunc(firstSeq[i-1], secondSeq[j-1]);
			v1 = M[_V_][(i-1)*DP_maximal+ j-1] + dist;
			v2 = M[_H_][(i-1)*DP_maximal+ j-1] + dist;
			v3 = M[_S_][(i-1)*DP_maximal+ j-1] + dist;
			M[_S_][i*DP_maximal+ j] = std::max(v1, std::max(v2, v3));
			if (M[_S_][i*DP_maximal+ j] == v3) D[_S_][i*DP_maximal+ j] = _S_;
			else if (M[_S_][i*DP_maximal+ j] == v1) D[_S_][i*DP_maximal+ j] = _V_;
			else D[_S_][i*DP_maximal+ j] = _H_;
		}
	}
	//build(ali, firstSeq, secondSeq, distFunc);
	i = m-1;
	j = n-1;
	v1=M[_V_][i*DP_maximal+ j];
	v2=M[_H_][i*DP_maximal+ j];
	v3=M[_S_][i*DP_maximal+ j];
	double maximal = std::max(v1, std::max(v2, v3));
	int k = -1;
	if(v3==maximal)k = _S_;
	else if(v2==maximal)k = _H_;
	else k = _V_;
	//trace_back
	alignment.clear();
	int count = 0;
	int matches = 0;
	int cur_case=k;
	int pre_case;
	for(;;)
	{
		if(i==0||j==0)break;
		pre_case=D[cur_case][i*DP_maximal+ j];
		switch (cur_case)
		{
			case _S_:
				alignment.push_back(pair<int,int>(i,j)); 
				i--;
				j--;
				++matches;
				break;
			case _V_:
				alignment.push_back(pair<int,int>(i,-j)); 
				i--;
				break;
			case _H_:
				alignment.push_back(pair<int,int>(-i,j)); 
				j--;
				break;
			default:
				cout << "ERROR!! -> advance_global: invalid direction D[" << k << "](" << i << ", " << j << ") = " 
				<< D[k][i*DP_maximal+ j] << endl;
				exit(-1);
		}
		cur_case=pre_case;
		count++;
	}
	while (j> 0) alignment.push_back(pair<int,int>(-i,j)),j--;
	while (i> 0) alignment.push_back(pair<int,int>(i,0)), i--;
	reverse(alignment.begin(), alignment.end());
	ali_sco=maximal;
	return matches;
}
int Seqres_DynaProg(string &seqres,string &ami_,vector <int> &mapping)
{
	//--[0]check
	int len=(int)seqres.length();
	int totnum=(int)ami_.length();

	//--[1]dynamic_programming
	int i,j;
	int head=0;
	int n1=len;    //SEQRES
	int n2=totnum; //ATOM
	vector <double> score;
	score.resize(len*totnum);
	for(i=0;i<n1;i++)
	{
		for(j=0;j<n2;j++)
		{
			if(seqres[i]==ami_[j+head])score.at(i*n2+j)=10;
			else score.at(i*n2+j)=-15;
		}
	}
	double sco;
	int matchs;
	vector<pair<int,int> > WWW_alignment;
	matchs=WWW_Advance_Align_Dyna_Prog_Double(n1,n2,score,-11,-1,-11,-1,0,0,0,0,
		WWW_alignment,sco);
	int lcmp=(int)WWW_alignment.size();
	
	//extract
	mapping.resize(len);
	for(i=0;i<len;i++)mapping[i]=-1; //default: NO
	int first,second;
	int retv=1;
	int lali=0;
	for(i=0;i<lcmp;i++)
	{
		first=WWW_alignment[i].first;
		second=WWW_alignment[i].second;
		if(first<=0)
		{
			if(second>0)
			{
				retv=0;
				continue;
			}
		}
		if(first>0 && second>0)
		{
			mapping[first-1]=second-1;
			lali++;
		}
	}
	//return
	return lali;
}



//========= XYZ format for point-cloud ==========//
/*
    6 DOg  -22.389   29.406   56.176 0  58
    6 DOh  -23.720   31.160   56.319 0  58
    7 KNa  -22.679   27.076   60.272 0  55
    7 KCb  -21.836   26.578   61.340 0  55
    7 KCc  -20.356   26.635   60.950 0  55
    7 KOd  -19.746   25.631   60.582 0  55
    7 KCe  -22.307   25.189   61.783 0  55
    7 KCf  -23.751   25.237   62.298 0  55
    7 KCg  -24.043   24.207   63.371 0  55
    7 KCh  -25.357   24.538   64.095 0  55
    7 KNi  -25.610   23.600   65.237 0  55
    8 QNa  -19.785   27.829   61.073 0  24
    8 QCb  -18.384   28.110   60.732 0  24
    8 QCc  -17.293   27.383   61.502 0  24
    8 QOd  -16.145   27.388   61.063 0  24
...
*/
//----- check insert_code ------//
int Check_Ins(string &in)
{
	int i=(int)in.length()-1;
	if(in[i]>='0'&&in[i]<='9')return 0;
	else return 1;
}
//----- check chain_code ------//
int Check_Chain(string &in)
{
	int i=0;
	if(in[i]=='|')return 0;  //-> null chain
	else return 1;
}

//--------- load XYZ with Bfactor ----------//
int Load_XYZ_Bfactor(string &fn, int bfac_col,
	vector <vector <vector <double> > > &xyz,
	vector <vector <string> > &str, vector <vector <string> > &lab, vector <vector <double> > &bfac, 
	vector <string> &resi)
{
	ifstream fin;
	string buf,temp;
	//read
	fin.open(fn.c_str(), ios::in);
	if(fin.fail()!=0)
	{
		fprintf(stderr,"list %s not found!!\n",fn.c_str());
		exit(-1);
	}
	resi.clear();
	xyz.clear();
	str.clear();
	lab.clear();
	bfac.clear();
	vector <double> point(3);
	vector <vector <double> > xyz_tmp;
	vector <string> str_tmp;
	vector <string> lab_tmp;
	vector <double> bfac_tmp;
	string prev="";
	string str_rec;
	int first=1;
	int count=0;
	for(;;)
	{
		if(!getline(fin,buf,'\n'))break;
		//-> get input
		vector <string> tmp_rec;
		int retv=Parse_Str_Str(buf,tmp_rec);
		if(retv<5)
		{
			fprintf(stderr,"xyz %s format bad!!\n",fn.c_str());
			exit(-1);
		}
		temp=tmp_rec[0];
		//check ins_code
		if(Check_Ins(temp)!=1)temp.push_back(' ');
		//check chain_code
		if(Check_Chain(temp)==0)temp=" "+temp;
		//record first
		if(first==1)
		{
			first=0;
			prev=temp;
		}
		if(temp!=prev)
		{
			resi.push_back(prev);
			xyz.push_back(xyz_tmp);
			str.push_back(str_tmp);
			lab.push_back(lab_tmp);
			bfac.push_back(bfac_tmp);
			xyz_tmp.clear();
			str_tmp.clear();
			lab_tmp.clear();
			bfac_tmp.clear();
			prev=temp;
			count++;
		}
		temp=tmp_rec[1];
		str_tmp.push_back(temp);
		point[0]=atof(tmp_rec[2].c_str());
		point[1]=atof(tmp_rec[3].c_str());
		point[2]=atof(tmp_rec[4].c_str());
		xyz_tmp.push_back(point);
		//-> addi
		string label="0";
		if(retv>5)label=tmp_rec[5];
		lab_tmp.push_back(label);
		//-> bfac
		double bfactor=0;
		if(bfac_col>0 && retv>=bfac_col)bfactor=atof(tmp_rec[bfac_col-1].c_str());
		bfac_tmp.push_back(bfactor);
	}
	//termi
	if(first==0)
	{
		resi.push_back(prev);
		xyz.push_back(xyz_tmp);
		str.push_back(str_tmp);
		lab.push_back(lab_tmp);
		bfac.push_back(bfac_tmp);
		count++;
	}
	//return
	return count;
}


//------------ output XYZ with remain ------------------//                     
void Output_PointCloud_AtomLevel(FILE *fp,
	vector <vector <vector <double> > > &xyz,
	vector <vector <string> > &str, vector <vector <string> > &lab, vector <vector <double> > &bfac, 
	vector <string> &resi)
{
	for(int i=0;i<(int)xyz.size();i++)
	{
		int len=(int)xyz[i].size();
		for(int j=0;j<len;j++)
		{
			fprintf(fp,"%7s %3s %8.3f %8.3f %8.3f %s %5.2f\n",
				resi[i].c_str(),str[i][j].c_str(),
				xyz[i][j][0],xyz[i][j][1],xyz[i][j][2],
				lab[i][j].c_str(),bfac[i][j]);
		}
	}
}

//--------------- count label ------------//
int Count_Label(string &hit_label,vector <string> &lab)
{
	int count=0;
	for(int i=0;i<(int)lab.size();i++)
	{
		//-> check label
		if(lab[i]==hit_label)count++;
	}
	return count;
}

//--------------- transfer label from A to B --------------//
int Transfer_Label(string &hit_label,
	vector <string> &strA, vector <string> &strB,
	vector <string> &labA, vector <string> &labB)
{
	int count=0;
	for(int i=0;i<(int)strA.size();i++)
	{
		//-> check label
		if(labA[i]!=hit_label)continue;
		//-> map label
		int strA_atom_lab=strA[i][2]-'a';
		for(int j=0;j<(int)strB.size();j++)
		{
			int strB_atom_lab=strB[j][2]-'a';
			if(strA_atom_lab==strB_atom_lab)
			{
				labB[j]=hit_label;
				count++;
				break;
			}
		}
	}
	return count;
}


//--------------- mapping label from bound to unbound --------------------//
void Mapping_Label(string &bound_xyz, string &unbound_xyz, string &outfile,
	double lali_thres, double label_thres)
{
	int bfac_col=7;
	string hit_label="1";
	//load bound_xyz
	vector <vector <vector <double> > > xyz1;
	vector <vector <string> > str1;
	vector <vector <string> > lab1;
	vector <vector <double> > bfac1;
	vector <string> resi1;
	int moln1=Load_XYZ_Bfactor(bound_xyz,bfac_col,xyz1,str1,lab1,bfac1,resi1);
	//load unbound_xyz
	vector <vector <vector <double> > > xyz2;
	vector <vector <string> > str2;
	vector <vector <string> > lab2;
	vector <vector <double> > bfac2;
	vector <string> resi2;
	int moln2=Load_XYZ_Bfactor(unbound_xyz,bfac_col,xyz2,str2,lab2,bfac2,resi2);
	//make mapping
	string seqres1="";
	for(int i=0;i<moln1;i++)seqres1.push_back(str1[i][0][0]);
	string seqres2="";
	for(int i=0;i<moln2;i++)seqres2.push_back(str2[i][0][0]);
	vector <int> mapping;
	int lali=Seqres_DynaProg(seqres2,seqres1,mapping);
	int maxlen=seqres1.length()>seqres2.length()?seqres1.length():seqres2.length();
	if(1.0*lali/maxlen<lali_thres)
	{
		fprintf(stderr,"lali %d / maxlen %d = %lf < lali_thres %lf \n",
			lali,maxlen,1.0*lali/maxlen,lali_thres);
		exit(-1);
	}
	//change atom-level label
	//-> count original label
	int orig_lab=0;
	for(int i=0;i<moln1;i++)
	{
		orig_lab+=Count_Label(hit_label,str1[i]);
	}
	//-> transfer original label
	int transfer_lab=0;
	for(int i=0;i<moln2;i++)
	{
		if(mapping[i]==-1)continue;
		int index=mapping[i];
		transfer_lab+=Transfer_Label(hit_label,str1[index],str2[i],lab1[index],lab2[i]);
	}
	//-> check label
	if(1.0*transfer_lab/orig_lab<label_thres)
	{
		fprintf(stderr,"transfer_lab %d / orig_lab %d = %lf < label_thres %lf \n",
			transfer_lab,orig_lab,1.0*transfer_lab/orig_lab,label_thres);
		exit(-1);
	}
	//output to file
	FILE *fp=fopen(outfile.c_str(),"wb");
	Output_PointCloud_AtomLevel(fp,xyz2,str2,lab2,bfac2,resi2);
	fclose(fp);
}


//-------- main ---------//
int main(int argc,char **argv)
{
	//------ Mapping_Label -------//
	{
		if(argc<6)
		{
			fprintf(stderr,"Mapping_Label <bound_xyz> <unbound_xyz> <out_file> \n");
			fprintf(stderr,"              <lali_thres> <label_thres> \n");
			fprintf(stderr,"[note]: lali_thres shall be set to 0.95, label_thres shall be set to 0.95\n");
			exit(-1);
		}
		string bound_xyz=argv[1];
		string unbound_xyz=argv[2];
		string out_file=argv[3];
		double lali_thres=atof(argv[4]);
		double label_thres=atof(argv[5]);
		//proc
		Mapping_Label(bound_xyz,unbound_xyz,out_file,lali_thres,label_thres);
		//exit
		exit(0);
	}
}