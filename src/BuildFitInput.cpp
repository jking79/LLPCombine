#include "BuildFitInput.h"
#include <TSystem.h>
#include <memory>
#include <regex>
#include <stdexcept>

namespace {
void ValidateInputFile(const std::string& path, const std::string& treeName){
	std::unique_ptr<TFile> file(TFile::Open(path.c_str()));
	if(!file || file->IsZombie())
		throw std::runtime_error("Could not open ROOT input " + path +
			". Check XRootD/EOS connectivity and the file URL; no FUSE fallback is used.");
	if(!file->Get<TTree>(treeName.c_str()))
		throw std::runtime_error("ROOT input " + path + " has no tree " + treeName);
}
}

BuildFitInput::BuildFitInput(){
	std::cout<<"Now just between us girls.... \n";
	ROOT::EnableImplicitMT();
}
void BuildFitInput::LoadBkg_KeyValue( std::string key, stringlist bkglist, double Lumi){
	//RDF df("kuSkimTree", bkglist);
	for( unsigned int i=0; i< bkglist.size(); i++){
		std::string subkey = key+"_"+std::to_string(i);
		//also make the event weight branch here while we have the correct bkg file
		float sumEvtWgt{};
		float xsec{};
		//float sums =0.;
		std::unique_ptr<TFile> f(TFile::Open(bkglist[i].c_str()));
		if(!f || f->IsZombie())
			throw std::runtime_error("Could not open ROOT input " + bkglist[i] +
				". Check XRootD/EOS connectivity and the file URL; no FUSE fallback is used.");
		if(!f->Get<TTree>("kuSkimTree"))
			throw std::runtime_error("ROOT input " + bkglist[i] + " has no tree kuSkimTree");
		TTree* configTree = (TTree*)f->Get("kuSkimConfigTree");
		if(!configTree)
			throw std::runtime_error("ROOT input " + bkglist[i] + " has no tree kuSkimConfigTree");
		configTree->SetBranchAddress("sumEvtWgt", &sumEvtWgt);
		configTree->SetBranchAddress("sCrossSection", &xsec);
		configTree->GetEntry(0);
		/*Long64_t n_entries = configTree->GetEntries();
    		for (Long64_t i = 0; i < n_entries; ++i) {
        		configTree->GetEntry(i);
			sums += sumEvtWgt;
		}*/
		//sumEvtWgt = sums;
		std::cout<<"calculated total sumEvtWgt "<< sumEvtWgt<<"\n";
		double wt{};
		wt = xsec*1000.*Lumi/sumEvtWgt;
		//save the weight for error propagation later
		bkg_evtwt[subkey] = wt;
		//auto tempdf = df.Define("evtwt", std::to_string(wt));
		ROOT::RDataFrame df("kuSkimTree", bkglist[i]);
		auto tempdf = df.Define("evtwt", "evtFillWgt * "+std::to_string(Lumi) );
		auto tempdf2 = tempdf.Define("evtwt2", "evtwt*evtwt");	

		//cast to RNode with uniqueptr
		rdf_BkgDict[subkey] = std::make_unique<RNode>(tempdf2);
		_base_rdf_BkgDict[subkey] = std::make_unique<RNode>(df);
		f->Close();
		
	}
}
//need to give Lumi per year (ie if want 400 inv fb total for only 2018, give 400; if want 400 total for 2017+2018, give 200 per year)
void BuildFitInput::LoadData_KeyValue( std::string key, stringlist datalist){
	//RDF df("kuSkimTree", bkglist);
	/*
	for( unsigned int i=0; i< datalist.size(); i++){
		std::string subkey = key+"_"+std::to_string(i);
cout << "subkey " << subkey << endl;
		ROOT::RDataFrame df("kuSkimTree", datalist[i]);
		_base_rdf_DataDict[subkey] = std::make_unique<RNode>(df);
		
		//also make the event weight branch here while we have the correct bkg file
		float sumEvtWgt{};
		//float xsec{};
		TFile* f = TFile::Open(datalist[i].c_str());
		TTree* configTree = (TTree*)f->Get("kuSkimConfigTree");
		configTree->SetBranchAddress("sumEvtWgt", &sumEvtWgt);
		//configTree->SetBranchAddress("sCrossSection", &xsec);
		configTree->GetEntry(0);
		//TODO - will need to update for data when sumEvtWgts are correct
		//for now just look at raw number of events for data
		double wt{};
		wt = 1.;//xsec*1000./sumEvtWgt;
		//save the weight for error propagation later
		data_evtwt[subkey] = wt;
		auto tempdf = df.Define("evtwt", std::to_string(wt));
		//cast to RNode with uniqueptr
		rdf_DataDict[subkey] = std::make_unique<RNode>(tempdf);
		f->Close();
		
	}
	*/
	for(const auto& path : datalist)
		ValidateInputFile(path, "kuSkimTree");
	ROOT::RDataFrame df("kuSkimTree", datalist);
	_base_rdf_DataDict[key] = std::make_unique<RNode>(df);
	double wt{};
        wt = 1.0;
	auto tempdf = df.Define("evtwt", std::to_string(wt));
	rdf_DataDict[key] = std::make_unique<RNode>(tempdf);
}

void BuildFitInput::LoadSig_KeyValue( std::string key, stringlist siglist, double Lumi){
	//RDF df("kuSkimTree", bkglist);
	std::cout << "sigkey " << key << std::endl;

	//year-suffixed signals take their lumi from the resolved sigLumi map, the rest the overall lumi
	std::string yr = LumiMap::SignalYearToken(key);
	if(yr != ""){
		if((_cfg.sigLumi.find(yr) != _cfg.sigLumi.end())){
			std::cout << "yr " << yr << " lumi " << _cfg.sigLumi[yr] << std::endl;
			Lumi = _cfg.sigLumi[yr];	
		}
		else{
			cout << "Lumi for year " << yr << " not specified in yaml. Setting to overall luminosity " << Lumi << endl;
		}
	}
	std::cout << "lumi " << Lumi << std::endl;
	
	for( unsigned int i=0; i< siglist.size(); i++){//signal keys are vector doubles (mode, mgo, mn2, mn1, ctau)
		//std::string subkey = key+"_"+std::to_string(i);//1 file per?
		std::string subkey = BFTool::GetSignalTokens( siglist[i]);
		if(yr != "")
			subkey += "_"+yr;
		//std::cout << "siglist[i] " << siglist[i] << " subkey " << subkey << std::endl;
		//std::cout << "subkey " << subkey << std::endl;
		//also make the event weight branch here while we have the correct bkg file
		int ntot{};
		float xsec{};
		//float sums =0.;
		std::unique_ptr<TFile> f(TFile::Open(siglist[i].c_str()));
		if(!f || f->IsZombie()){
			throw std::runtime_error("Signal ROOT input could not be opened: " + siglist[i]);
		}
		if(!f->Get<TTree>("kuSkimTree"))
			throw std::runtime_error("Signal ROOT input " + siglist[i] + " has no kuSkimTree");
		TTree* configTree = (TTree*)f->Get("kuSkimConfigTree");
		if(!configTree){
			throw std::runtime_error("Signal ROOT input " + siglist[i] + " has no kuSkimConfigTree");
		}
		configTree->SetBranchAddress("nTotEvts", &ntot);//cross section is genweight!!
		configTree->SetBranchAddress("sCrossSection", &xsec);
		int mctype = 0;
		if(configTree->GetBranch("sMCType")) configTree->SetBranchAddress("sMCType", &mctype);
		configTree->GetEntry(0);
		if(mctype == 2){
			fastsim_sig_keys.insert(subkey);
			cout << "sample " << subkey << " is FastSim (sMCType == 2): Trigger_* requirements will be dropped" << endl;
		}
		//catch for signal samples with bad weights
		if(ntot == 0){
			cout << "sample " << subkey << " has bad weights. Skipping..." << endl;
			f->Close();
			continue;
		}
		
		ROOT::RDataFrame df("kuSkimTree", siglist[i]);
		_base_rdf_SigDict[subkey] = std::make_unique<RNode>(df);
		
		/*Long64_t n_entries = configTree->GetEntries();
                for (Long64_t i = 0; i < n_entries; ++i) {
                        configTree->GetEntry(i);
                        sums += ntot;
                }*/
            
                //ntot = sums;

		//std::cout<<"calculated total ntot "<< ntot<<"\n";
		double wt{};
		wt = xsec*1000.*Lumi/((float)ntot);
		//save the weight for error propagation later
		sig_evtwt[subkey] = wt;
		//std::cout<<"subkey:"<< subkey<< "wt:"<<wt<<"\n";
		//#auto tempdf = df.Define("evtwt", std::to_string(wt));
		auto tempdf = df.Define("evtwt", "evtFillWgt * "+std::to_string(Lumi) );
		auto tempdf2 = tempdf.Define("evtwt2", "evtwt*evtwt");

		//cast to RNode with uniqueptr
		rdf_SigDict[subkey] = std::make_unique<RNode>(tempdf2);
		f->Close();
		
	}
}
void BuildFitInput::BuildReweights(){
	//this will only ever be applied to signal models
	//build decay reweight branch
	double Z_old = _cfg.sampleZrate;
	double Z_new = _cfg.targetZrate;
	double G_old = _cfg.sampleGrate;
	double G_new = _cfg.targetGrate;
	for (const auto& dfkey :rdf_SigDict){
		if (Z_old != -1){
        	std::cout<<"building decay weight for key:"<< dfkey.first <<"\n";
			//only initialize if the config nubmers are not default values
			auto tempdf = rdf_SigDict[dfkey.first]->Define("decayWeight",
    			[=](bool isZZ, bool isGZ, bool isGG) {
				//std::cout<<"WEIGHT got:"<<ReweightTool::DecayReweight( isZZ, isGZ, isGG, Z_old, Z_new, G_old, G_new )<<"\n";
			return ReweightTool::DecayReweight( isZZ, isGZ, isGG, Z_old, Z_new, G_old, G_new );
    		},
    		{"Evt_isZZ","Evt_isGZ","Evt_isGG"});
		
        rdf_SigDict[dfkey.first] = std::make_unique<RNode>(tempdf);
		}
    }
	
	float tau_old = float(_cfg.sampleLifetime);
   	float tau_new = float(_cfg.targetLifetime);
	//build a reweight branch for each xa and xb lifetime, do it inefficiently by looping and replacing rdf for a then reloop and do b
	for (const auto& dfkey :rdf_SigDict){
		if (tau_old != -1 ){
			std::cout<<"building Xa lifetime  weight for key:"<< dfkey.first <<"\n";
            //only initialize if the config nubmers are not default values
            auto tempdf = rdf_SigDict[dfkey.first]->Define("xawt",
                [=](float ctau) {
				return ReweightTool::LifetimeReweight(ctau, tau_old, tau_new);
            },
            {"Xa_ctau"});
        
        rdf_SigDict[dfkey.first] = std::make_unique<RNode>(tempdf);
		}
    }
	//doing b now
	for (const auto& dfkey :rdf_SigDict){
        if (tau_old != -1 ){
            std::cout<<"building Xb lifetime  weight for key:"<< dfkey.first <<"\n";
            //only initialize if the config nubmers are not default values
            auto tempdf = rdf_SigDict[dfkey.first]->Define("xbwt",
                [=](float ctau) {
                return ReweightTool::LifetimeReweight(ctau, tau_old, tau_new);
            },
            {"Xb_ctau"});

        rdf_SigDict[dfkey.first] = std::make_unique<RNode>(tempdf);
        }
    }

	//based on the configuration available make new evtwt branch for signal (and evtwt2)
	//evtwt already exists so ill make evtrwt and evtrwt2, if no reweighting is being done evtrwt is a copy of evtwt
	if(tau_old == -1 && Z_old == -1){//do no reweighting
 		std::cout<<"Building signal weights with no reweighting\n";
		for (const auto& dfkey :rdf_SigDict){
			auto temp1 = rdf_SigDict[dfkey.first]->Define("evtrwt", "evtwt");	
			auto temp2 = temp1.Define("evtrwt2","evtwt2");
			rdf_SigDict[dfkey.first] = std::make_unique<RNode>(temp2);
		}
	}
	if( tau_old == -1 && Z_old != -1){ //do only the decay reweighting
			std::cout<<"Building signal weights with only decay reweighting\n";
			for (const auto& dfkey :rdf_SigDict){
			auto temp1 = rdf_SigDict[dfkey.first]->Define("evtrwt", "evtwt*decayWeight");
            auto temp2 = temp1.Define("evtrwt2","evtrwt*evtrwt");
            rdf_SigDict[dfkey.first] = std::make_unique<RNode>(temp2);
			}
	}
	if( tau_old != -1 && Z_old == -1){ //onlly do lifetime reweigting
			 std::cout<<"Building signal weights with only lifetime reweighting\n";
			 for (const auto& dfkey :rdf_SigDict){
			auto temp1 = rdf_SigDict[dfkey.first]->Define("evtrwt", "evtwt*xawt*xbwt");
            auto temp2 = temp1.Define("evtrwt2","evtrwt*evtrwt");
            rdf_SigDict[dfkey.first] = std::make_unique<RNode>(temp2);
			 }
	}
	if( tau_old != -1 && Z_old != -1 ){// reweight both lifetime and decay
			std::cout<<"Building signal weights with both liftetime and decay reweighting \n";
			for (const auto& dfkey :rdf_SigDict){
			auto temp1 = rdf_SigDict[dfkey.first]->Define("evtrwt", "evtwt*xawt*xbwt*decayWeight");
            auto temp2 = temp1.Define("evtrwt2","evtrwt*evtrwt");
            rdf_SigDict[dfkey.first] = std::make_unique<RNode>(temp2);
			}
	}
		
	
}
void BuildFitInput::BuildRVBranch(){
	
	for (const auto& dfkey :rdf_BkgDict){
		//std::cout<<"building Rv for key:"<< dfkey <<"\n";
		auto tempdf = rdf_BkgDict[dfkey.first]->Define("Rv", "2.0*(rjrMVSum[1])/rjrASMass[1]");
		rdf_BkgDict[dfkey.first] = std::make_unique<RNode>(tempdf);
	}
	for (const auto& dfkey :rdf_SigDict){
		//std::cout<<"building Rv for key:"<< dfkey <<"\n";
		auto tempdf = rdf_SigDict[dfkey.first]->Define("Rv", "2.0*(rjrMVSum[1])/rjrASMass[1]");
		rdf_SigDict[dfkey.first] = std::make_unique<RNode>(tempdf);
	}
}
void BuildFitInput::BuildScaledEvtWt(double Lumi){
	
	for (const auto& dfkey :rdf_BkgDict){
                std::cout<<"building Rv for key:"<< dfkey.first <<"\n";
                auto tempdf = rdf_BkgDict[dfkey.first]->Define("LumiEvtWt", "evtFillWgt*"+std::to_string(Lumi));
                rdf_BkgDict[dfkey.first] = std::make_unique<RNode>(tempdf);
        }
        for (const auto& dfkey :rdf_SigDict){
                std::cout<<"building Rv for key:"<< dfkey.first <<"\n";
                auto tempdf = rdf_SigDict[dfkey.first]->Define("LumiEvtWt", "evtFillWgt*"+std::to_string(Lumi));
                rdf_SigDict[dfkey.first] = std::make_unique<RNode>(tempdf);
        }
	for (const auto& dfkey :rdf_DataDict){
                std::cout<<"building Rv for key:"<< dfkey.first <<"\n";
		auto tempdf = rdf_DataDict[dfkey.first]->Define("LumiEvtWt", "1");
		rdf_DataDict[dfkey.first] = std::make_unique<RNode>(tempdf);
	}

}
void BuildFitInput::LoadData_byMap( map< std::string, stringlist>& DataDict ){
	
	for (const auto& pair : DataDict) {
		std::cout<<"Loading RDataFrame for: "<<pair.first<<"\n";
		LoadData_KeyValue( pair.first, pair.second);
	}

}
void BuildFitInput::LoadBkg_byMap( map< std::string, stringlist>& BkgDict, double Lumi ){
	
	for (const auto& pair : BkgDict) {
		std::cout<<"Loading RDataFrame for: "<<pair.first<<"\n";
		LoadBkg_KeyValue( pair.first, pair.second, Lumi );
	}

}
void BuildFitInput::LoadSig_byMap( map< std::string, stringlist>& SigDict, double Lumi ){
	
	for (const auto& pair : SigDict) {
		std::cout<<"Loading RDataFrame for: "<<pair.first<<"\n";
		LoadSig_KeyValue( pair.first, pair.second, Lumi );
	}
	
}
void BuildFitInput::FilterRegions( std::string filterName, std::string filterCuts ){
	
	std::cout<<"Building bkg nodes with "<< filterName <<"\n";
	for (const auto& it : rdf_BkgDict){
		bkg_filtered_dataframes[ std::make_pair(it.first,filterName) ] = std::make_unique<RN> ( (it.second)->Filter(filterCuts, filterName) );
	}
	std::cout<<"Building sig nodes with "<< filterName <<"\n";
	//FastSim ntuples carry no HLT decision (all Trigger_* false), so treat every Trigger_* term as passing
	static const std::regex trigger_re("\\bTrigger_\\w+\\b");
	const std::string fastsimCuts = std::regex_replace(filterCuts, trigger_re, "true");
	for (const auto& it : rdf_SigDict){
		const std::string& cuts = fastsim_sig_keys.count(it.first) ? fastsimCuts : filterCuts;
		sig_filtered_dataframes[ std::make_pair(it.first,filterName) ] = std::make_unique<RN> ( (it.second)->Filter(cuts, filterName) );
	}
	std::cout<<"Building data nodes with "<< filterName <<"\n";
	for (const auto& it : rdf_DataDict){
		data_filtered_dataframes[ std::make_pair(it.first,filterName) ] = std::make_unique<RN> ( (it.second)->Filter(filterCuts, filterName) );
	}


		
}
void BuildFitInput::ReportRegions(int verbosity){
	std::cout<<"Reporting bkg nodes ...  \n";
	for (const auto& it : _base_rdf_BkgDict){
		if( verbosity > 0 ){
			std::cout<<it.first<<": \n";
			(it.second)->Report()->Print();
			std::cout<<"\n";
		}else{
			(it.second)->Report();
		}
	}
	std::cout<<"Reporting sig nodes ... \n";
	for (const auto& it : _base_rdf_SigDict){
		if( verbosity > 0 ){
			std::cout<<it.first<<": \n";
			(it.second)->Report()->Print();
			std::cout<<"\n";
		}else{
			(it.second)->Report();
		}
	}
}
countmap BuildFitInput::CountRegions(nodemap& filtered_df){
	std::cout<<"Loading Count action ...  \n";
	countmap countResults{};
	for (const auto& it : filtered_df){
		ROOT::RDF::RResultPtr<long long unsigned int> count_result = (it.second)->Count();
//std::cout << "doing counts for " <<  it.first.first << " " << it.first.second << std::endl;
		countResults[std::make_pair( it.first.first, it.first.second) ] = count_result;		
	}
	return countResults;
}
summap BuildFitInput::SumRegions(std::string branchname, nodemap& filtered_df){
	std::cout<<"Loading Sum action  ... \n";
	summap sumResults{};
	for ( const auto& it: filtered_df){
		ROOT::RDF::RResultPtr<double>  sum_result = (it.second)->Sum(branchname);
		sumResults[std::make_pair( it.first.first, it.first.second) ] = sum_result;
	}
	return sumResults;		
}

void BuildFitInput::PrintCountReports( countmap countResults) {
	std::cout<<"Reporting counts ... \n";
	for (const auto& it : countResults){
	ROOT::RDF::RResultPtr<long long unsigned int> count_result = it.second;
		std::cout<<it.first.first<<" "<< it.first.second<<" "<<*count_result<<"\n";
	}
	std::cout<<"\n";
	
}
void BuildFitInput::PrintSumReports( summap sumResults){
	std::cout<<"Reporting sums ... \n";
	for (const auto& it : sumResults){
	ROOT::RDF::RResultPtr<double> sum_result = it.second;
		std::cout<<it.first.first<<" "<<it.first.second<<" "<<*sum_result<<"\n";
	}
	std::cout<<"\n";
}
errormap BuildFitInput::ComputeStatError( summap sumResults){
	std::cout<<"Computing statistical error (sum of evtwt^2) ... \n";
	errormap errorResults{};
	for (const auto& it : sumResults){
		ROOT::RDF::RResultPtr<double> sum_result = it.second;
		double err = std::sqrt( *sum_result );
		errorResults[std::make_pair( it.first.first, it.first.second)] = err;
	}
	return errorResults;

}
errormap BuildFitInput::ComputeStatError( countmap countResults, map< std::string, double >& evtwt ){
	std::cout<<"Computing statistical error ... \n";
	errormap errorResults{};
 	for (const auto& it : countResults){
        // Access key and values from both maps
        ROOT::RDF::RResultPtr<long long unsigned int> count_result = it.second;
        double count = (double) *count_result;
		double err = evtwt[it.first.first] * std::sqrt( count );
		errorResults[std::make_pair( it.first.first, it.first.second)] = err;
    }
    return errorResults;

}
void BuildFitInput::FullReport( countmap countResults, summap sumResults, errormap errorResults ){

	std::cout<<"BkgKey RawEvt WtEvt Err\n";
    // Iterate as long as both iterators are valid (assuming same size and keys)
	for (const auto& it : countResults){
        // Access key and values from both maps
        proc_cut_pair key = it.first;
        ROOT::RDF::RResultPtr<long long unsigned int> count_result = it.second;
        int count = *(count_result);
        double sum = *(sumResults[key]);
        double err = errorResults[key];

        std::cout << key.first<<" "<<key.second<<" " << count<<" "<<sum<<" "<<err << std::endl;

    }

}

std::map<std::string, Process*> BuildFitInput::CombineBkgs( std::map<std::string, Process*>& bkgProcs ){
	//build the set of backgrounds
	std::map<std::string, Process*> combinedBkgProcs{};
	for( const auto& it : bkgProcs){
		std::string procname = it.first;
		
		//check for key, if it doesn't exist create it
		procname = BFTool::SplitString( procname, "_")[0] ;
		if( combinedBkgProcs.find(procname) == combinedBkgProcs.end()){
			//key was not found, make a new proc and put it in the map
			Process* newproc = new Process(procname, 0, 0 ,0);
			combinedBkgProcs[procname] = newproc;
		}
		
		//if it is in there already, add up the  pieces with the existing components
		combinedBkgProcs[procname]->Add(bkgProcs[it.first]);
		
	}
	//for( const auto& it: combinedBkgProcs){//loop back through and sqrt the errors
	//	combinedBkgProcs[it.first]->FixError();
	//}
	return combinedBkgProcs;
}

void BuildFitInput::CreateBin(std::string binname){
	Bin* bin = new Bin();
	bin->binname = binname;
	analysisbins[binname] = bin;
}

BuildFitInput::BinSplitInfo BuildFitInput::ResolveBinSplit(const std::string& binname) const{
	std::size_t split_pos = binname.rfind("_");
	if(split_pos == std::string::npos || split_pos + 1 >= binname.size())
		return {};

	std::string suffix = binname.substr(split_pos + 1);
	if(LumiMap::IsKnownRun(suffix))
		return {BinSplitMode::Run, suffix};
	if(LumiMap::IsKnownYear(suffix))
		return {BinSplitMode::Year, suffix};
	return {};
}

std::string BuildFitInput::StripSignalYearToken(const std::string& procname, const std::string& proc_year) const{
	if(proc_year.empty())
		return procname;
	std::size_t split_pos = procname.rfind("_");
	if(split_pos == std::string::npos)
		return procname;
	return procname.substr(0, split_pos);
}

bool BuildFitInput::ShouldAddProcessToBin(const BinSplitInfo& split, const std::string& proc_year) const{
	if(split.mode == BinSplitMode::Inclusive)
		return true;
	if(proc_year.empty())
		return false;
	if(split.mode == BinSplitMode::Year)
		return split.suffix == proc_year;

	return LumiMap::RunOfYear(proc_year) == split.suffix;
}

void BuildFitInput::AddOrMergeProcess(std::map<std::string, Process*>& processes, Process* proc) const{
	if(processes.count(proc->procname) > 0){
		processes[proc->procname]->Add(proc);
		delete proc;
	}
	else{
		processes.insert({proc->procname, proc});
	}
}

void BuildFitInput::ConstructBkgBinObjects( countmap countResults, summap sumResults, errormap errorResults ){
	for( const auto& it: countResults ){
		proc_cut_pair cutpairkey = it.first;
		std::string procname = it.first.first;
		std::string binname = cutpairkey.second;
		Process* thisproc = new Process(procname, *countResults[cutpairkey], *sumResults[cutpairkey], errorResults[cutpairkey]);
		analysisbins[ binname ]->bkgProcs.insert({procname, thisproc} ); 
	}
	// get the combined dictionary now
	for(const auto& it: analysisbins ){
		std::map<std::string, Process*> combinedBkgProcs = CombineBkgs(  it.second->bkgProcs );
		it.second->combinedProcs = combinedBkgProcs;
	}	
	
}

void BuildFitInput::AddDataToBinObjects( countmap countResults, summap sumResults, errormap errorResults, std::map<std::string, Bin*>& analysisbins){
	//std::string binnametest = "Ch10CReq1PhoTightIsoPromptBin00";
	for(const auto& it: analysisbins ){
		std::string binname = it.first;
		analysisbins[binname]->totalData.first = "data";
		analysisbins[binname]->totalData.second = new Process("data");
	}
	for( const auto& it: countResults ){
		proc_cut_pair cutpairkey = it.first;
		std::string procname = it.first.first;
		std::string binname = cutpairkey.second;
		//cout << "procname " << procname << " binname " << binname << " cutpairkey " << cutpairkey.first << " " << cutpairkey.second << endl;
		//if(binname.find(binnametest) != std::string::npos)
		//	std::cout << "procname " << procname << " binname " << binname << std::endl;
		BinSplitInfo split = ResolveBinSplit(binname);
		std::string proc_year = LumiMap::DataYearToken(procname);
		if(!ShouldAddProcessToBin(split, proc_year))
			continue;

		Process* thisproc = nullptr;
		if(!_unblind && (binname.find("SR") != string::npos))
			thisproc = new Process( procname, 1e-12, 1e-12, 1e-12);
		else
			thisproc = new Process( procname, *countResults[cutpairkey], *sumResults[cutpairkey], errorResults[cutpairkey]);
		analysisbins[binname]->totalData.second->Add(thisproc);
		AddOrMergeProcess(analysisbins[binname]->dataProcs, thisproc);
	}
	
}
/*
void BuildFitInput::AddCombinedDataToBinObjects( countmap countResults, summap sumResults, errormap errorResults, std::map<std::string, Bin*>& analysisbins){
	for(const auto& it: analysisbins ){
		std::string binname = it.first;
		analysisbins[binname]->data.first = "data";
		analysisbins[binname]->data.second = new Process("data");
		for( const auto& it2: countResults){

			proc_cut_pair cutpairkey = it2.first;
			if( binname != cutpairkey.second ) continue;
			std::string binname2 = it2.first.second;
			std::string procname = "data";//it2.first.first;
			std::cout << "procname " << procname << " binname " << binname2 << " cutpairkey " << cutpairkey.first << " " << cutpairkey.second << endl;
			if(!_unblind && (binname.find("SR") != string::npos)){
				Process* thisproc = new Process( procname, 1e-12, 1e-12, sqrt(1e-12));
				analysisbins[binname]->data.second->Add(thisproc);
				break;
			}
			else{
				Process* thisproc = new Process( procname, *countResults[cutpairkey], *sumResults[cutpairkey], errorResults[cutpairkey]);
				analysisbins[binname]->data.second->Add(thisproc);
			}

		}
	}
}
*/
void BuildFitInput::AddMCClosureDataToBinObjects(std::map<std::string, Bin*>& analysisbins){
	for(const auto& it: analysisbins ){
		std::string binname = it.first;
		analysisbins[binname]->totalData.first = "totalData";
		analysisbins[binname]->totalData.second = new Process("totalData");
		for(const auto& it2: analysisbins[binname]->combinedProcs){
			analysisbins[binname]->totalData.second->Add(it2.second);
		}
		//analysisbins[binname]->totalData.second->FixError();
	}
}
void BuildFitInput::AddSigToBinObjects( countmap countResults, summap sumResults, errormap errorResults, std::map<std::string, Bin*>& analysisbins){
	for( const auto& it: countResults ){
		proc_cut_pair cutpairkey = it.first;
		std::string binname = cutpairkey.second;
		if(analysisbins.count(binname) == 0)
			continue;

		std::string procname = it.first.first;
		std::string proc_year = LumiMap::SignalYearToken(procname);
		BinSplitInfo split = ResolveBinSplit(binname);
		if(!ShouldAddProcessToBin(split, proc_year))
			continue;

		if(split.mode == BinSplitMode::Inclusive || split.mode == BinSplitMode::Run)
			procname = StripSignalYearToken(procname, proc_year);

		Process* thisproc = new Process( procname, *countResults[cutpairkey], *sumResults[cutpairkey], errorResults[cutpairkey]);
		AddOrMergeProcess(analysisbins[binname]->signals, thisproc);
	}
}
void BuildFitInput::PrintBins(int verbosity){
	for(const auto& it: analysisbins){
		std::cout<<"Bin: "<< it.second->binname << "\n";
		//loop over raw bkg procs
		if(verbosity >= 3){
			for(const auto& it2: it.second->bkgProcs ){
				std::cout<<"   "<<it2.second->procname<<" "<< it2.second->nevents <<" "<<it2.second->wnevents<<" "<<it2.second->staterror<<"\n";
			}
		}
		if(verbosity > 0){
			for(const auto& it2: it.second->combinedProcs){
				std::cout<<"   "<< it2.second->procname<<" "<<it2.second->nevents <<" "<<it2.second->wnevents<<" "<<it2.second->staterror<<"\n";
			}
			//data - if specified	
			if(it.second->totalData.second != nullptr) std::cout<<"   "<< it.second->totalData.second->procname<<" "<<it.second->totalData.second->nevents <<" "<<it.second->totalData.second->wnevents<<" "<<it.second->totalData.second->staterror<<"\n";
		}
		if(verbosity >= 1){
			for(const auto& it2: it.second->signals){
				std::cout<<"   "<< it2.second->procname<<" "<<it2.second->nevents <<" "<<it2.second->wnevents<<" "<<it2.second->staterror<<"\n";
			}	
		}
	}
}





	
		
