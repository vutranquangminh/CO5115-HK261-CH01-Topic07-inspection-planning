# **Mô hình hóa bài toán, hình học và visibility**

TV1: Nguyễn Hoàng Việt (`NHViet03`). Mã nguồn: `interfaces.py`, `geometry/` (`mesh.py`, `camera.py`, `bvh.py`, `candidates.py`, `visibility.py`, `cache.py`, `study.py`), `tests/fixtures/visibility_6x4.py`, `tests/test_geometry.py`, `configs/geometry_study.json`, `data/meshes/`.

Trạng thái: hoàn thành bản nháp kèm số liệu thực nghiệm của riêng tầng hình học (`geometry/`). Các bảng thời gian, bộ đếm độc lập ngôn ngữ, ablation 30 seed và giản lược mesh dưới đây được sinh trực tiếp từ `python -m geometry.study all --config configs/geometry_study.json --out results/tv1`. Phần kết luận toàn cục của cả báo cáo sẽ được ghép ở tuần 6 sau khi tích hợp đủ kết quả từ `setcover/` (TV2), `tsp/` + `bircher/` (TV3), `routing/` + `experiments/` (TV4) và `extensions/` (TV5).

## **1. Giới thiệu và các hướng tiếp cận**

Kiểm tra tự động các công trình hạ tầng lớn (cầu đường, tháp đồng hồ, nhà máy điện mặt trời, tổ hợp cao tầng) bằng máy bay không người lái (UAV) mang camera đòi hỏi một chu trình bay không va chạm sao cho toàn bộ bề mặt công trình đều được ghi hình đạt chuẩn quang học với quãng đường bay ngắn nhất. Khác với bài toán phủ mặt phẳng 2D (lawn-mowing / boustrophedon), trong không gian 3D công trình có hình học lồi lõm tùy ý, tự che khuất (self-occlusion), và tư thế camera thuộc không gian cấu hình 5 bậc tự do $(x, y, z, \psi, \phi) \in \mathbb{R}^3 \times [-\pi, \pi] \times [-\frac{\pi}{2}, \frac{\pi}{2}]$.

Trong văn헌 robot bay, ba nhánh tiếp cận tiêu biểu giải quyết bài toán này theo các đánh đổi rất khác nhau:

| Hướng tiếp cận | Công trình đại diện | Ý tưởng cốt lõi | Ưu điểm | Hạn chế |
| :---- | :---- | :---- | :---- | :---- |
| **Lấy mẫu lại viewpoint lặp hai bước** | Bircher et al., *ICRA* 2015 / *Autonomous Robots* 2016 (`StructuralInspectionPlanner`) | Gán mỗi tam giác một viewpoint khả thi ban đầu, tối ưu tour bằng LKH, sau đó lặp việc lấy mẫu lại viewpoint trong miền nhìn thấy của từng tam giác để giảm chi phí nối cạnh trước/sau rồi gọi lại LKH | Xét trực tiếp chi phí đường bay khi tinh chỉnh vị trí chụp; tương thích tự nhiên với ràng buộc cảm biến trên triangle mesh | Phải giữ một viewpoint cho mỗi mặt hoặc cụm mặt nên số điểm dừng lớn khi mesh mịn; mỗi vòng lặp tốn nhiều truy vấn ray casting + TSP |
| **Phân rã phân cấp dựa trên skeleton** | Feng et al., *ICRA* 2024 (`FC-Planner`, arXiv:2309.13882) | Trích xuất đường xương (ROSA skeleton) của công trình, chia không gian thành các vùng con đơn giản dọc nhánh xương, sinh ít viewpoint chất lượng cao theo từng vùng rồi nối tuyến toàn cục | Chia để trị giảm mạnh kích thước từng bài toán con; tốc độ lập kế hoạch nhanh hơn trên $10\times$ và đạt coverage $\approx 97{,}5\%$ trên cảnh *Pipe* | Thuật toán trích skeleton 3D phức tạp, nhạy tham số trên bề mặt mỏng hoặc hở; khó phân tích cận xấp xỉ lý thuyết |
| **Tách hai pha: Set Cover + Metric TSP** | Chvátal (1979) + Lin–Kernighan–Helsgaun / Christofides (pipeline chính của nhóm) | Rời rạc hóa không gian thành tập ứng viên hữu hạn $V$, dựng ma trận nhị phân $\mathrm{Vis} \in \{0,1\}^{|F|\times|V|}$, giải Set Cover chọn tập nhỏ nhất $S \subseteq V$ đạt ngưỡng phủ $\tau$, rồi giải TSP không va chạm trên $S$ | Tách biệt sạch sẽ hình học 3D với tối ưu tổ hợp; cho phép chứng minh chặt chẽ cận $H(\Delta) \le \ln n + 1$ (pha 1), cận $2$ / $1{,}5$ (pha 2) và đo optimality gap qua ILP / Held–Karp | Pha 1 tối thiểu $|S|$ mà bỏ qua khoảng cách không gian giữa các viewpoint nên chịu sai số tách pha so với TSP with Neighborhoods (TSPN) |

**Lý do nhóm chọn kiến trúc hai pha Set Cover + TSP làm trục chính** (kèm tái hiện vòng lặp Bircher ở TV3 và phương pháp gộp ở TV5): (i) ma trận $\mathrm{Vis}$ và ma trận khoảng cách $D$ đóng vai trò giao diện toán học tường minh giúp 5 thành viên phát triển, kiểm thử và đo gap độc lập trên từng bài toán NP-khó kinh điển; (ii) cung cấp mốc chuẩn (baseline) có cận xấp xỉ chứng minh được trước khi đối chiếu thực nghiệm với Bircher (2016) và metaheuristic chọn đồng thời viewpoint + tour.

## **2. Mô hình hình thức và ký hiệu chung**

Ký hiệu dưới đây được thống nhất cho toàn bộ báo cáo:

* **Bề mặt công trình (Triangle Mesh):** $\mathcal{M} = (P_{\mathcal{M}}, F)$ gồm tập đỉnh $P_{\mathcal{M}} \subset \mathbb{R}^3$ và tập $n = |F|$ mặt tam giác $F = \{f_1, \dots, f_n\}$. Mỗi tam giác $f \in F$ có trọng tâm $\mathbf{c}_f \in \mathbb{R}^3$, pháp tuyến đơn vị hướng ra ngoài $\mathbf{n}_f \in \mathbb{S}^2$, và diện tích $a_f > 0$. Tổng diện tích bề mặt là $A = \sum_{f \in F} a_f$.
* **Không gian tự do và bán kính an toàn UAV:** gọi $\Omega_{\text{solid}} \subset \mathbb{R}^3$ là phần đặc của công trình và $r_{\text{uav}} \ge 0$ là bán kính an toàn. Tập vị trí hợp lệ của tâm UAV là $\mathcal{X}_{\text{free}} = \{\mathbf{p} \in \mathbb{R}^3 \setminus \Omega_{\text{solid}} : \operatorname{dist}(\mathbf{p}, \mathcal{M}) \ge r_{\text{uav}}\}$.
* **Mô hình camera $\mathcal{C} = (\alpha_h, \alpha_v, d_{\min}, d_{\max}, \theta_{\max})$:** trường nhìn ngang/dọc $\alpha_h, \alpha_v \in (0, \pi)$ (hoặc nón đối xứng góc $\alpha$), khoảng cách làm việc $[d_{\min}, d_{\max}]$ với $0 < d_{\min} < d_{\max}$, và góc tới tối đa $\theta_{\max} \in (0, \frac{\pi}{2}]$.
* **Tập viewpoint ứng viên:** $V = \{v_1, \dots, v_m\}$, mỗi ứng viên $v = (\mathbf{p}_v, \psi_v, \phi_v)$ gồm vị trí $\mathbf{p}_v \in \mathcal{X}_{\text{free}}$, góc phương vị (yaw) $\psi_v \in [-\pi, \pi]$ và góc ngẩng (pitch) $\phi_v \in [-\frac{\pi}{2}, \frac{\pi}{2}]$ tính bằng radian.
* **Quan hệ nhìn thấy và ma trận visibility:** $\mathrm{Vis} \in \{0, 1\}^{n \times m}$, trong đó $\mathrm{Vis}[f, v] = 1$ khi và chỉ khi cặp $(f, v)$ thỏa đồng thời bốn kiểm tra hình học ở Mục 3. Ký hiệu $\mathrm{Vis}(v) = \{f \in F : \mathrm{Vis}[f, v] = 1\}$ là tập mặt nhìn thấy từ $v$, $F_{\text{cov}} = \bigcup_{v \in V} \mathrm{Vis}(v)$ là tập mặt phủ được với diện tích $A_{\text{cov}} = \sum_{f \in F_{\text{cov}}} a_f$.
* **Khoảng cách không va chạm:** với hai viewpoint $u, v \in V$, $d_{\text{free}}(u, v)$ là độ dài đường đi ngắn nhất không cắt vật cản giãn nở trong $\mathcal{X}_{\text{free}}$ (xấp xỉ trên lưới voxel 26-láng giềng kèm bao đóng metric ở `routing/`, thỏa bất đẳng thức tam giác).

**Định nghĩa bài toán hai pha:**
* **Pha 1 (Weighted Partial Set Cover — TV2):** Cho $(\mathrm{Vis}, \{a_f\}_{f\in F}, \tau)$ với ngưỡng $\tau \in (0, 1]$. Tìm tập con $S \subseteq V$ có lực lượng $|S|$ nhỏ nhất sao cho diện tích phủ đạt $\sum_{f \in \bigcup_{v \in S} \mathrm{Vis}(v)} a_f \ge \tau \cdot A_{\text{cov}}$ (tỷ lệ phủ toàn cục trên toàn mesh là $\sum_{f \in \text{Cov}(S)} a_f / A$).
* **Pha 2 (Metric TSP — TV3):** Cho tập viewpoint đã chọn $S = \{v_{s_1}, \dots, v_{s_k}\}$ và ma trận khoảng cách đối xứng $D \in \mathbb{R}_{\ge 0}^{k \times k}$ với $D_{ij} = d_{\text{free}}(v_{s_i}, v_{s_j})$. Tìm hoán vị chu trình $\pi = (\pi_0, \dots, \pi_{k-1})$ trên $\{0, \dots, k-1\}$ cực tiểu hóa độ dài chu trình khép kín $L(\pi) = \sum_{i=0}^{k-1} D_{\pi_i, \pi_{(i+1) \bmod k}}$.

Giao diện hàm đã chốt cố định trong `PLAN.md` mục 3:
* `load_mesh(path, target_faces) -> Mesh` (`.vertices`, `.faces`, `.normals`, `.areas`)
* `generate_candidates(mesh, n, seed, mode) -> np.ndarray` kích thước `(n, 5)`
* `visibility_matrix(mesh, cands, cam) -> scipy.sparse.csr_matrix` kích thước `(|F|, |V|)`

## **3. Mô hình camera và bốn kiểm tra visibility**

Từ góc $(\psi_v, \phi_v)$ của viewpoint $v$, trục quang học đơn vị $\mathbf{d}_v$, trục ngang $\mathbf{r}_v$ và trục đứng $\mathbf{u}_v$ của hệ quy chiếu camera (roll bằng $0$, trục $+Z$ hướng lên; suy biến tại cực $|\cos\phi_v| < 10^{-8}$ dùng trục tham chiếu $\mathbf{e}_y$) được xác định bởi:

$$\mathbf{d}_v = (\cos\phi_v\cos\psi_v,\; \cos\phi_v\sin\psi_v,\; \sin\phi_v), \quad \mathbf{r}_v = \frac{\mathbf{d}_v \times \mathbf{e}_z}{\|\mathbf{d}_v \times \mathbf{e}_z\|_2}, \quad \mathbf{u}_v = \mathbf{r}_v \times \mathbf{d}_v.$$

Xét vector nối từ camera tới trọng tâm tam giác $\mathbf{w} = \mathbf{c}_f - \mathbf{p}_v$, khoảng cách $d = \|\mathbf{w}\|_2$ và hướng tia đơn vị $\hat{\mathbf{w}} = \mathbf{w} / d$. Mặt $f$ được coi là nhìn thấy từ $v$ ($\mathrm{Vis}[f, v] = 1$) khi vượt qua đủ bốn điều kiện:

1. **Đúng tầm (Range check):** $d_{\min} \le d \le d_{\max}$ (tránh va chạm gần dưới $d_{\min}$ và tránh độ phân giải mặt đất GSD quá thô trên $d_{\max}$).
2. **Trong hình chóp trường nhìn (Frustum check):** đặt $z_{\text{cam}} = \mathbf{w} \cdot \mathbf{d}_v$, $x_{\text{cam}} = |\mathbf{w} \cdot \mathbf{r}_v|$, $y_{\text{cam}} = |\mathbf{w} \cdot \mathbf{u}_v|$. Điểm $\mathbf{c}_f$ nằm trong hình chóp chữ nhật $\alpha_h \times \alpha_v$ khi:
   $$z_{\text{cam}} > 0, \quad x_{\text{cam}} \le z_{\text{cam}} \tan\frac{\alpha_h}{2}, \quad y_{\text{cam}} \le z_{\text{cam}} \tan\frac{\alpha_v}{2}.$$
   (Nếu cấu hình truyền `fov_deg` đơn lẻ, kiểm tra rút gọn về hình nón $\hat{\mathbf{w}} \cdot \mathbf{d}_v \ge \cos(\alpha / 2)$.)
3. **Góc tới bề mặt (Incidence / grazing check):** tia nhìn từ mặt về camera $-\hat{\mathbf{w}}$ tạo với pháp tuyến ngoài $\mathbf{n}_f$ góc không quá $\theta_{\max}$ (mặt quay lưng có $-\hat{\mathbf{w}} \cdot \mathbf{n}_f \le 0$ tự động bị loại):
   $$-\hat{\mathbf{w}} \cdot \mathbf{n}_f \ge \cos\theta_{\max}.$$
4. **Không bị che khuất (Line-of-sight / Occlusion check):** đoạn thẳng mở $\mathbf{p}_v + t\hat{\mathbf{w}}$ với $t \in (\varepsilon_{\text{ray}}, d - \varepsilon_{\text{target}})$ không cắt bất kỳ tam giác nào $f' \in F \setminus \{f\}$ của mesh ($\varepsilon_{\text{ray}} = 10^{-6}\max(1, d)$, $\varepsilon_{\text{target}} = 10^{-5}\max(1, d)$).

**Thứ tự lọc thực tế trong mã (`geometry/visibility.py`):** ba kiểm tra đầu chỉ tốn vài phép nhân-cộng vector hóa $O(1)$ mỗi cặp nên được thực hiện trước theo đúng thứ tự (Range $\to$ Frustum $\to$ Incidence) để cắt bỏ hơn $99\%$ số cặp; chỉ những cặp sống sót mới sinh tia truy vấn BVH ở Kiểm tra 4.

```text
VISIBILITY-MATRIX(M = (V_M, F), V, cam):
  bvh <- BUILD-SAH-BVH(M, leaf_size = 8)
  rows <- [], cols <- []
  for batch B of viewpoints in V:
    W[f, v] <- c_f - p_v;  dist_sq[f, v] <- ||W[f, v]||_2^2
    P1 <- {(f, v) : d_min^2 <= dist_sq[f, v] <= d_max^2}                 // Kiểm tra 1: tầm xa
    P2 <- {(f, v) in P1 : z_cam > 0 and |x_cam| <= z_cam*tan(alpha_h/2)
                                    and |y_cam| <= z_cam*tan(alpha_v/2)} // Kiểm tra 2: frustum
    P3 <- {(f, v) in P2 : -(W[f,v]/dist) . n_f >= cos(theta_max)}        // Kiểm tra 3: góc tới
    blocked <- BVH-ANY-HIT-BEFORE(bvh, origins=p_v, dirs=W/dist, d=dist, ignore=f, pairs=P3)
    append {(f, v) in P3 : not blocked} to (rows, cols)
  return CSR-MATRIX(rows, cols, shape = (|F|, |V|))
```

**Bất biến và tính đúng:** mỗi bước lọc chỉ loại các cặp vi phạm điều kiện cần tương ứng; ở Kiểm tra 4, dung sai tọa độ tỷ cự $u, v \ge -10^{-7}, u + v \le 1 + 10^{-7}$ đảm bảo tia đi đúng qua cạnh chung của hai tam giác tường không bị lọt khe số học dấu phẩy động, trong khi khoảng mở $t < d - \varepsilon_{\text{target}}$ và điều kiện `tri_id != f` giữ cho mặt đích $f$ và các mặt kề chung đỉnh/cạnh không tự che chính trọng tâm $\mathbf{c}_f$. Unit test `test_bvh_matches_bruteforce_on_real_stl_mesh` và `test_occlusion_blocks_face_behind_wall` đối chiếu ma trận của BVH với vét cạn Möller–Trumbore đạt sai khác đúng bằng $0$ phần tử (`(vis_bvh != vis_bf).nnz == 0`).

## **4. Sinh viewpoint ứng viên và giản lược mesh**

### **4.1 Ba chiến lược sinh ứng viên (`geometry/candidates.py`)**

Hàm `generate_candidates(mesh, n, seed, mode)` sinh mảng `(n, 5)` gồm `[x, y, z, yaw, pitch]` với bộ sinh số ngẫu nhiên độc lập `np.random.default_rng(seed)`:

* **`normal` (Normal-offset sampling):** chọn tam giác $f \in F$ với xác suất tỷ lệ thuận với diện tích $p_f = a_f / A$; lấy điểm $\mathbf{q} \in f$ phân bố đều theo tọa độ tỷ cự (gấp đối xứng khi $r_1 + r_2 > 1$); lấy hướng dịch $\tilde{\mathbf{n}} = \operatorname{normalize}(\mathbf{n}_f + \boldsymbol{\delta})$ với $\boldsymbol{\delta} \sim \mathcal{N}(\mathbf{0}, 0{,}25^2 \mathbf{I}_3)$ (giữ $\tilde{\mathbf{n}} \cdot \mathbf{n}_f \ge 0{,}35$ để luôn nằm phía ngoài mặt phẳng tam giác) và khoảng cách $d \sim \mathcal{U}[d_{\text{low}}, d_{\text{high}}]$; đặt $\mathbf{p} = \mathbf{q} + d\tilde{\mathbf{n}}$ và hướng trục quang học nhìn thẳng về $\mathbf{q}$. Chiến lược này tập trung mật độ mẫu vào các hốc lõm, sân trong và gầm cầu.
* **`uniform` (Uniform shell sampling):** lấy mẫu đều vị trí $\mathbf{p}$ trong hộp bao mở rộng $[\mathbf{b}_{\min} - d_{\text{high}}, \mathbf{b}_{\max} + d_{\text{high}}]$, chỉ giữ các điểm nằm trong lớp vỏ khoảng cách tới bề mặt $[ \max(r_{\text{clear}}, 0{,}5 d_{\text{low}}),\; d_{\text{high}} ]$ (truy vấn qua `cKDTree` dựng trên đỉnh + trung điểm cạnh + trọng tâm mặt), rồi hướng camera về trọng tâm mặt gần nhất cộng nhiễu góc nhỏ $\mathcal{N}(0, 0{,}12^2)$. Các điểm đứng xa góc lồi thường bao quát cùng lúc nhiều mặt phẳng lớn.
* **`hybrid` (50% `normal` + 50% `uniform`):** trộn nửa số mẫu theo `normal` (bảo toàn khả năng phủ góc khuất $A_{\text{cov}}$) và nửa số mẫu theo `uniform` (tăng số mặt nhìn thấy mỗi viewpoint ở vùng thoáng), sau đó hoán vị ngẫu nhiên theo `seed`.

**Loại bỏ ứng viên nằm trong vật thể (`is_inside_mesh`):** với mesh khép kín (watertight — mọi cạnh vô hướng kề chẵn tam giác), một điểm nằm trong $\Omega_{\text{solid}}$ khi tia bắn ra vô cùng cắt bề mặt một số lẻ lần (định lý đường cong Jordan 3D). Để khử nhiễu số học khi tia sượt đúng đỉnh/cạnh, mã bắn 3 tia có hệ số góc vô tỷ không song song trục tọa độ qua BVH và lấy biểu quyết đa số ($\ge 2/3$ tia có số giao điểm lẻ). Đồng thời `cKDTree` loại mọi điểm vi phạm khoảng cách an toàn `clearance` tới bề mặt. Với bề mặt hở đáy (như địa hình `solarPlant.stl`), hàm tự động chuyển sang kiểm tra nửa không gian pháp tuyến có dấu gần nhất.

### **4.2 Giản lược mesh bằng Quadric Error Metric (`geometry/mesh.py`)**

Khi nạp mô hình thực tế lớn qua `load_mesh(path, target_faces)`, nhóm tự cài thuật toán thu gọn cạnh theo sai số bậc hai **Garland–Heckbert QEM (1997)**: mỗi mặt $f$ có phương trình mặt phẳng $\mathbf{p}_f = (\mathbf{n}_f^\top, -\mathbf{n}_f^\top \mathbf{v}_{f,0})^\top$ đóng góp ma trận $4 \times 4$ có trọng số diện tích $\mathbf{Q}_f = a_f \mathbf{p}_f \mathbf{p}_f^\top$ vào ba đỉnh (các cạnh biên hở được cộng thêm mặt phẳng vuông góc trọng số lớn để giữ biên). Mỗi cạnh $(i, j)$ có chi phí co rút $\min_{\mathbf{v}} \tilde{\mathbf{v}}^\top (\mathbf{Q}_i + \mathbf{Q}_j)\tilde{\mathbf{v}}$ giải đóng bằng quy tắc Cramer $3 \times 3$, quản lý trong **lazy binary min-heap** kèm kiểm tra chống lật pháp tuyến ($\mathbf{n}_{\text{mới}} \cdot \mathbf{n}_{\text{cũ}} \ge \cos\theta_{\text{flip}}$). Với mesh thô cực lớn ($> 15.000$ mặt như `MBS.obj` gốc $85.352$ mặt của FC-Planner), bước tiền xử lý gom cụm đỉnh Rossignac–Borrel $O(|F|)$ đưa mesh về cỡ trung gian trước khi tinh chỉnh bằng QEM.

## **5. Ray casting với BVH và phân tích độ phức tạp**

### **5.1 Cấu trúc BVH và duyệt theo bó tia (Wavefront Traversal)**

Để tránh kiểm tra vét cạn mọi tam giác cho từng tia, `geometry/bvh.py` dựng cây nhị phân hộp bao trục **AABB Bounding Volume Hierarchy (BVH)** từ trên xuống với kích thước lá $L = 8$. Tại mỗi nút trong, thuật toán chia 8 thùng dọc trục trọng tâm dài nhất và đánh giá hàm chi phí **Surface Area Heuristic (SAH)**:

$$C_{\text{SAH}}(B_L, B_R) = 1 + \frac{\operatorname{SA}(B_L)}{\operatorname{SA}(B_P)} |F_L| + \frac{\operatorname{SA}(B_R)}{\operatorname{SA}(B_P)} |F_R|,$$

chọn lát cắt cực tiểu hóa xác suất tia xuyên qua hộp con (rơi về chia trung vị khi trọng tâm suy biến). Khi truy vấn che khuất cho $R$ tia (`any_hit_before`), thay vì vòng lặp Python từng tia đơn lẻ, mã duyệt cây theo **mặt sóng tia hoạt động** `(node_id, active_rays)`: tại mỗi nút BVH, phép thử giao đoạn thẳng–AABB (slab test) và phép thử Möller–Trumbore ở nút lá được vector hóa trên mảng tia còn sống, đồng thời loại ngay tia vừa bị che khỏi mặt sóng trước khi sang nhánh anh em (early-exit).

### **5.2 Độ phức tạp thời gian và bộ nhớ**

Đặt $n = |F|$ là số tam giác, $m = |V|$ là số ứng viên, $R \le n \cdot m$ là số cặp sống sót sau Kiểm tra 1–3 (số tia thực sự phải bắn), và $\mathrm{nnz} \le R$ là số mục bằng $1$ trong $\mathrm{Vis}$.

| Thành phần | Thời gian (trường hợp kỳ vọng / thực tế) | Thời gian (xấu nhất) | Bộ nhớ | Cấu trúc dữ liệu gắn kèm |
| :---- | :---- | :---- | :---- | :---- |
| Nạp & hàn đỉnh STL/OBJ | $O(n \log n)$ | $O(n \log n)$ | $O(n)$ | Mảng đỉnh lượng tử hóa + sắp xếp từ điển |
| Giản lược QEM ($C$ phép co) | $O(|E|\log|E| + C d_{\max}\log|E|)$ | $O(n^2 \log n)$ | $O(n)$ | Lazy binary min-heap + danh sách mặt kề đỉnh |
| Dựng cây SAH-BVH (8 thùng) | $O(n \log n)$ | $O(n^2)$ (suy biến chia lệch, được chặn về $O(n\log n)$ nhờ fallback `argpartition` trung vị) | $O(n)$ ($\le 2\lceil n/L\rceil - 1$ nút) | Mảng phẳng liên tiếp (`bbox_min`, `bbox_max`, `left`, `right`, `tri_order`) |
| Kiểm tra 1–3 (theo lô $B$) | $O(n \cdot m)$ | $O(n \cdot m)$ | $O(n \cdot B)$ | Khối tensor NumPy kích thước $|F| \times B$ ($B = 256$) |
| Kiểm tra 4 **không có BVH** | $\Theta(R \cdot n)$ | $O(n^2 m)$ | $O(n)$ | Duyệt phẳng toàn bộ mảng tam giác Möller–Trumbore |
| Kiểm tra 4 **có SAH-BVH** | $O(R \log n)$ | $O(R \cdot n)$ (khi mọi hộp bao chồng khít lên nhau) | $O(n + \min(R, P_{\text{pkt}}))$ | Cây nhị phân AABB + mặt sóng gói $P_{\text{pkt}} = 16.384$ tia |
| Lưu trữ ma trận $\mathrm{Vis}$ (CSR) | — | — | $\Theta(n + \mathrm{nnz})$ | `scipy.sparse.csr_matrix` (`int8` data + `int32` indices + `int32` indptr) |

**So sánh bộ nhớ ma trận thưa và đặc:** bảng đặc $\{0,1\}^{n \times m}$ tốn $n \cdot m$ byte, trong khi CSR tốn $1 \cdot \mathrm{nnz} + 4 \cdot \mathrm{nnz} + 4(n + 1) = 5\,\mathrm{nnz} + 4(n+1)$ byte. Vì mỗi camera chỉ nhìn một phần nhỏ công trình hướng về nó, mật độ $\rho = \mathrm{nnz}/(nm)$ trên các công trình thực tế chỉ khoảng $0{,}25\% \text{–} 2{,}5\%$, giúp CSR tiết kiệm hàng chục lần bộ nhớ.

## **6. Thực nghiệm**

### **6.1 Thiết lập và nguồn dữ liệu**

* **Môi trường chạy (`results/tv1/env.json`, mã ở commit `4b60dad`):** macOS arm64 (Apple Silicon), Python 3.14.7, NumPy 2.5.5, SciPy 1.18.1, chạy đơn luồng. Tái lập toàn bộ bằng lệnh:
  `python -m geometry.study all --config configs/geometry_study.json --out results/tv1`
* **Quy chuẩn đo:** thời gian thực thi đo bằng trung vị 3 lần lặp liên tiếp khi **tắt** `tracemalloc`; bộ nhớ đỉnh đo ở lượt chạy riêng có bật `tracemalloc` (đúng quy tắc trong `.agents/skills/verification-before-completion`). Mọi thí nghiệm ngẫu nhiên chạy đủ **30 seed cố định (`0..29`)**, báo cáo **trung vị `[Q1; Q3]`** và kiểm định cặp **Wilcoxon signed-rank hai phía kèm hiệu chỉnh Holm**.
* **Bộ mesh thử nghiệm (`data/meshes/`):** gồm 3 công trình tổng hợp khép kín (`l_building` 448 mặt, `u_building` 608 mặt có sân trong lõm, `bridge` 1.296 mặt có trụ gầm cầu) và **2 công trình benchmark thực tế từ hai bài báo gốc**: `BigBen.stl` (526 mặt, cao $95{,}9\text{ m}$, nguyên bản từ `ethz-asl/StructuralInspectionPlanner` của Bircher et al. 2016) và `mbs_3k.stl` (2.499 mặt, dài $100{,}8\text{ m}$, thu gọn từ `MBS.obj` 85.352 mặt của tổ hợp Marina Bay Sands trong `HKUST-Aerial-Robotics/FC-Planner`, ICRA 2024). Camera mặc định: frustum chữ nhật $90^\circ \times 60^\circ$, $\theta_{\max} = 60^\circ$, tầm nhìn $[1{,}0;\, 12{,}0]\text{ m}$ ($[1{,}5;\, 18{,}0]\text{ m}$ cho hai công trình lớn `big_ben` và `mbs`).

### **6.2 Kiểm chứng độ phức tạp: BVH so với vét cạn và bộ nhớ CSR**

Bảng 1 đo trên họ hình trụ có nắp khi tăng $|F|$ từ $144$ lên $3.078$ ở cố định $|V| = 200$ (`results/tv1/scaling_faces.csv`).

**Bảng 1.** So sánh BVH và vét cạn (Brute-force) theo số mặt $|F|$ ($|V| = 200$, trung vị 3 lần chạy).

| $\|F\|$ | Số tia $R$ | Vét cạn: thời gian (s) | Vét cạn: phép thử tam giác / tia | BVH: thời gian tổng (s) | BVH: dựng cây (s) | BVH: nút thăm / tia | BVH: phép thử tam giác / tia | Tăng tốc thời gian | Giảm phép thử tam giác | Bộ nhớ đỉnh BVH / Vét cạn (MB) |
| ----: | ----: | ----: | ----: | ----: | ----: | ----: | ----: | ----: | ----: | ----: |
| 144 | 1.379 | 0,0073 | 144,0 | 0,0043 | 0,0009 | 4,87 | 3,14 | $1{,}7\times$ | $45{,}9\times$ | 2,38 / 6,29 |
| 196 | 1.835 | 0,0118 | 196,0 | 0,0046 | 0,0011 | 5,30 | 2,93 | $2{,}6\times$ | $66{,}8\times$ | 3,21 / 8,52 |
| 378 | 3.332 | 0,0393 | 378,0 | 0,0095 | 0,0024 | 7,99 | 3,87 | $4{,}1\times$ | $97{,}7\times$ | 6,10 / 16,31 |
| 770 | 6.853 | 0,1473 | 770,0 | 0,0191 | 0,0047 | 10,12 | 4,87 | $7{,}7\times$ | $158{,}2\times$ | 12,41 / 33,16 |
| 1.540 | 13.296 | 0,5662 | 1.540,0 | 0,0506 | 0,0108 | 13,15 | 4,93 | $11{,}2\times$ | $312{,}1\times$ | 24,85 / 66,22 |
| 3.078 | 26.210 | 1,9253 | 3.078,0 | 0,0848 | 0,0185 | 16,07 | 5,61 | **$22{,}7\times$** | **$548{,}8\times$** | 49,58 / 132,23 |

**Đối chiếu hệ số góc hồi quy log–log (`results/tv1/scaling_fits.json`) với lý thuyết:**
* **Theo số mặt $|F|$ (cố định $|V|=200$, nên số tia $R \propto |F|$):** số phép thử tam giác mỗi tia của vét cạn có hệ số góc đúng bằng **$1{,}000$** ($R^2 = 1{,}000$), kéo theo tổng thời gian vét cạn tăng bậc hai với hệ số góc **$1{,}842$** ($R^2 = 1{,}000 \approx \Theta(|F|^2)$). Ngược lại, với SAH-BVH, số phép thử tam giác mỗi tia tăng rất chậm từ $3{,}14$ lên $5{,}61$ (hệ số góc log–log chỉ **$0{,}212$**, phù hợp tăng trưởng dưới đa thức $O(\log |F|)$), nên tổng thời gian BVH tăng gần tuyến tính theo $|F|$ với hệ số góc **$1{,}036$** ($R^2 = 0{,}991$, khớp $\tilde{O}(|F|)$). Ở $|F| = 3.078$, BVH giảm $549\times$ số phép giao tam giác và chạy nhanh hơn $22{,}7\times$.
* **Theo số ứng viên $|V| \in \{100, \dots, 3.200\}$ trên `mbs` ($|F|=2.499$, `scaling_views.csv`):** số lượt thăm nút BVH tăng tuyến tính với hệ số góc **$1{,}045$** ($R^2 = 0{,}999$) và thời gian tăng với hệ số góc **$0{,}892$** ($R^2 = 0{,}991$). Ở $|V| = 3.200$ ($7.996.800$ cặp), mật độ ma trận $\mathrm{Vis}$ chỉ là **$0{,}282\%$** ($\mathrm{nnz} = 22.555$): lưu dạng CSR chỉ tốn **$119{,}9\text{ KB}$** so với **$7.809{,}4\text{ KB}$** của ma trận đặc (nhỏ hơn **$65{,}1\times$**).

### **6.3 Profiling và phễu lọc 4 kiểm tra (`results/tv1/profiling.json`)**

Chạy `cProfile` trên `mbs` ($|F| = 2.499$ mặt, $|V| = 800$ ứng viên, tổng cộng $1.999.200$ cặp $(f, v)$):
* **Phân rã thời gian từng bước (tổng $0{,}194\text{ s}$):** nạp mesh $2{,}6\text{ ms}$ ($1{,}3\%$), dựng SAH-BVH 899 nút $18{,}6\text{ ms}$ ($9{,}6\%$), sinh $800$ ứng viên kèm loại điểm trong vật thể $12{,}3\text{ ms}$ ($6{,}3\%$, loại 26 mẫu rơi vào lòng tháp), và tính ma trận `visibility_matrix` $160{,}9\text{ ms}$ ($82{,}8\%$).
* **Hiệu quả của phễu lọc 4 bước:** từ $1.999.200$ cặp ban đầu, Kiểm tra 1 (tầm xa) giữ lại $114.599$ cặp (**$5{,}73\%$**); Kiểm tra 2 (frustum $90^\circ \times 60^\circ$) giảm còn $34.391$ cặp (**$1{,}72\%$**); Kiểm tra 3 (góc tới $\le 60^\circ$) giảm còn đúng **$9.008$ tia ($0{,}45\%$)**. Nhờ đặt Kiểm tra 4 ở cuối, **99,55% số cặp đã bị loại bằng đại số tuyến tính $O(1)$ trước khi bắn tia**. Trong $9.008$ tia bắn đi, BVH phát hiện **$3.396$ tia ($37{,}7\%$)** bị che khuất bởi ba tòa tháp và sàn SkyPark của Marina Bay Sands, để lại $\mathrm{nnz} = 5.612$ ($0{,}28\%$).
* **Điểm nghẽn bên trong `visibility_matrix` (`cProfile`):** `bvh.any_hit_before` chiếm **$82{,}7\%$** thời gian tích lũy (trong đó riêng hàm giao tam giác `_moller_trumbore_any` chiếm $57{,}0\%$ tích lũy, chủ yếu ở `np.cross` $38{,}2\%$ và `c_einsum` $7{,}0\%$), còn toàn bộ Kiểm tra 1–3 cộng lại chỉ chiếm **$17{,}3\%$**. Điều này xác nhận Kiểm tra 4 là nút cổ chai tính toán duy nhất của tầng hình học.

### **6.4 Ablation chiến lược lấy mẫu và số ứng viên $|V|$ (30 seed)**

Bảng 2 tổng hợp trung vị `[Q1; Q3]` trên 30 seed tại $|V| = 300$ (`results/tv1/ablation_summary.csv`), và Bảng 3 trình bày kiểm định cặp Wilcoxon sau hiệu chỉnh Holm (`results/tv1/ablation_tests.csv`). Cột $|S|_{95\%}$ là số viewpoint greedy cần để phủ $95\%$ diện tích phủ được $A_{\text{cov}}$.

**Bảng 2.** So sánh ba chiến lược sinh ứng viên ở $|V| = 300$, 30 seed (trung vị `[Q1; Q3]`).

| Mesh ($\|F\|$) | Chiến lược | Diện tích phủ được $A_{\text{cov}}/A$ (%) | Số mặt TB / viewpoint | $\|S\|_{95\%}$ trên $A_{\text{cov}}$ | Thời gian (ms) |
| :---- | :---- | :---- | ----: | :---- | ----: |
| `l_building` (448) | `normal` | 100,00 `[99,78; 100,00]` | 10,89 | 26,0 `[25,0; 28,0]` | 7,8 |
| `l_building` (448) | `uniform` | 99,78 `[99,39; 100,00]` | 10,31 | 26,0 `[25,2; 26,8]` | 13,2 |
| `l_building` (448) | `hybrid` | 100,00 `[99,78; 100,00]` | 10,85 | 26,0 `[25,2; 27,0]` | 13,6 |
| `u_building` (608) | `normal` | **99,26** `[98,73; 99,67]` | 10,81 | 39,0 `[37,0; 40,8]` | 10,5 |
| `u_building` (608) | `uniform` | 95,39 `[94,45; 96,34]` | 10,13 | 40,0 `[38,0; 42,0]` | 16,9 |
| `u_building` (608) | `hybrid` | **99,18** `[98,68; 99,67]` | 10,67 | **37,0** `[36,2; 39,0]` | 18,9 |
| `bridge` (1.296) | `normal` | **100,00** `[100,00; 100,00]` | 49,51 | 18,0 `[17,0; 19,0]` | 44,5 |
| `bridge` (1.296) | `uniform` | 99,89 `[99,72; 99,98]` | 50,16 | 18,5 `[18,0; 19,8]` | 42,3 |
| `bridge` (1.296) | `hybrid` | **100,00** `[100,00; 100,00]` | 50,30 | **17,0** `[16,2; 17,0]` | 49,0 |
| `big_ben` (526) | `normal` | **90,64** `[89,18; 91,60]` | 4,15 | 93,0 `[91,2; 95,0]` | 15,1 |
| `big_ben` (526) | `uniform` | 85,28 `[83,49; 86,81]` | 3,33 | 84,0 `[81,2; 88,0]`* | 15,1 |
| `big_ben` (526) | `hybrid` | 88,29 `[86,98; 89,46]` | 3,74 | 90,5 `[87,2; 92,8]` | 15,5 |
| `mbs_1k` (1.000) | `normal` | **72,68** `[71,37; 74,14]` | 3,44 | 105,5 `[102,2; 106,8]` | 25,8 |
| `mbs_1k` (1.000) | `uniform` | 69,90 `[67,61; 71,64]` | 4,11 | 92,0 `[90,0; 96,0]`* | 27,5 |
| `mbs_1k` (1.000) | `hybrid` | 72,13 `[69,91; 74,33]` | 3,78 | 99,0 `[96,2; 100,0]` | 27,8 |

*(\*Lưu ý quan trọng khi đọc $|S|_{95\%}$ ở `big_ben` và `mbs_1k` với $|V|=300$: `uniform` có $A_{\text{cov}}$ thấp hơn đáng kể nên ngưỡng $0{,}95 A_{\text{cov}}$ dễ hơn; không được kết luận `uniform` cần ít viewpoint hơn ở vùng chưa bão hòa $A_{\text{cov}}$.)*

**Bảng 3.** Kiểm định Wilcoxon bắt cặp theo seed kèm hiệu chỉnh Holm (15 phép thử mỗi metric, $|V|=300$).

| Công trình | Cặp so sánh | Chênh lệch trung vị $\Delta(A_{\text{cov}}/A)$ (%) | $p_{\text{Holm}}$ ($A_{\text{cov}}$) | Chênh lệch trung vị $\Delta\|S\|_{95\%}$ | $p_{\text{Holm}}$ ($\|S\|_{95\%}$) |
| :---- | :---- | ----: | ----: | ----: | ----: |
| `u_building` | `normal` vs `uniform` | **+3,45** | $2{,}24 \times 10^{-5}$ | −1,5 | $0{,}231$ |
| `u_building` | `hybrid` vs `uniform` | **+3,54** | $2{,}24 \times 10^{-5}$ | **−1,5** | **$2{,}93 \times 10^{-3}$** |
| `u_building` | `hybrid` vs `normal` | −0,16 | $1{,}000$ | −1,5 | $0{,}415$ |
| `bridge` | `hybrid` vs `uniform` | **+0,07** | **$4{,}21 \times 10^{-4}$** | **−2,0** | **$4{,}16 \times 10^{-4}$** |
| `bridge` | `hybrid` vs `normal` | 0,00 | $0{,}692$ | **−1,0** | **$0{,}047$** |
| `big_ben` | `normal` vs `uniform` | **+5,52** | **$2{,}79 \times 10^{-8}$** | +9,0* | $5{,}80 \times 10^{-5}$ |
| `big_ben` | `hybrid` vs `uniform` | **+3,68** | **$1{,}40 \times 10^{-5}$** | +6,0* | $3{,}07 \times 10^{-3}$ |
| `mbs_1k` | `normal` vs `uniform` | **+3,41** | **$9{,}90 \times 10^{-4}$** | +12,0* | $2{,}84 \times 10^{-5}$ |

**Nhận xét thiết kế từ ablation:**
1. **Về độ phủ tối đa $A_{\text{cov}}/A$:** trên mọi công trình có hốc lõm (sân trong chữ U, gầm cầu `bridge`, tháp `big_ben`, khe giữa 3 tháp `mbs_1k`), `normal` vượt `uniform` có ý nghĩa thống kê rất mạnh sau hiệu chỉnh Holm ($+3{,}4\%$ đến $+5{,}5\%$, $p_{\text{Holm}} \le 9{,}9 \times 10^{-4}$), vì lấy mẫu đều trong hộp bao hiếm khi rơi đúng vị trí VÀ hướng nhìn chui vào lòng sân hẹp hay gầm cầu.
2. **Về sự kết hợp `hybrid`:** trên `u_building` và `bridge` (nơi cả `normal` và `hybrid` đều đạt $A_{\text{cov}} \ge 99{,}2\%$), `hybrid` giữ nguyên độ phủ của `normal` ($p_{\text{Holm}} \ge 0{,}69$, không khác biệt) nhưng giảm có ý nghĩa số viewpoint $|S|_{95\%}$ so với cả `uniform` ($p_{\text{Holm}} = 2{,}9 \times 10^{-3}$ trên `u_building`, $4{,}2 \times 10^{-4}$ trên `bridge`) lẫn `normal` ($p_{\text{Holm}} = 0{,}047$ trên `bridge`). Tương tự khi tăng $|V| = 800$ trên `big_ben` (cả ba đều đạt $A_{\text{cov}} > 99{,}2\%$), `hybrid` đạt $A_{\text{cov}} = 99{,}61\%$ cao nhất đồng thời giảm $|S|_{95\%}$ xuống $83{,}0$ so với $85{,}0$ của `normal`. Vì vậy **`hybrid` được chọn làm chế độ mặc định khuyến nghị** khi $|V| \ge 300$.
3. **Độ nhạy theo $|V| \in \{100, 200, 300, 500, 800\}$:** trên `l_building` và `u_building`, $A_{\text{cov}}$ bão hòa gần $100\%$ từ $|V| = 300\text{–}500$, trong khi $|S|_{95\%}$ giảm đơn điệu từ $29{,}5$ ($|V|=200$) xuống $22{,}5$ ($|V|=800$) trên `l_building` nhờ tập ứng viên giàu góc nhìn chồng lấn hơn. Với công trình cao $96\text{ m}$ như `big_ben`, cần $|V| \ge 500$ để $A_{\text{cov}}$ vượt $97\%$ ($51{,}7\%$ ở $|V|=100 \to 88{,}3\%$ ở $|V|=300 \to 97{,}2\%$ ở $|V|=500 \to 99{,}6\%$ ở $|V|=800$).

### **6.5 Thực nghiệm giản lược 6 mức trên hai mesh thực tế (`results/tv1/simplification.csv`)**

**Bảng 4.** Ảnh hưởng của giản lược QEM 6 mức trên `BigBen.stl` và `mbs_3k.stl` ($|V| = 400$, `hybrid`, 30 seed).

| Công trình | Số mặt sau QEM | Diện tích bề mặt ($\text{m}^2$) | Tỷ lệ bảo toàn diện tích (%) | Thời gian QEM (ms) | Thời gian tính $\mathrm{Vis}$ (ms) | $\mathrm{nnz}(\mathrm{Vis})$ trung vị | $A_{\text{cov}}/A$ (%) | $\|S\|_{95\%}$ trung vị `[Q1; Q3]` |
| :---- | ----: | ----: | ----: | ----: | ----: | ----: | ----: | :---- |
| `big_ben` | 526 (gốc) | 4.219,7 | 100,00 | 0,0 | 14,91 | 1.492,5 | 93,76 | 93,0 `[89,2; 97,0]` |
| `big_ben` | 400 | 4.217,7 | 99,95 | 9,8 | 11,26 | 1.130,0 | 93,43 | 87,0 `[85,2; 89,8]` |
| `big_ben` | 300 | 4.201,2 | 99,56 | 14,4 | 8,92 | 854,5 | 94,00 | 81,0 `[78,0; 84,0]` |
| `big_ben` | **200** | 4.159,9 | **98,58** | 15,9 | **5,72** | 583,5 | 95,16 | 70,5 `[68,0; 72,8]` |
| `big_ben` | 140 | 4.133,5 | 97,96 | 18,0 | 4,17 | 422,5 | 95,51 | 61,0 `[60,0; 63,0]` |
| `big_ben` | 89 | 4.039,2 | 95,72 | 19,0 | 2,67 | 308,0 | 96,77 | 47,0 `[45,2; 49,0]` |
| `mbs` | 2.499 (gốc) | 8.787,7 | 100,00 | 0,0 | 67,35 | 3.524,5 | 78,68 | 141,0 `[139,0; 145,0]` |
| `mbs` | 1.599 | 8.689,5 | 98,88 | 59,6 | 44,71 | 2.283,0 | 79,98 | 124,5 `[118,2; 126,8]` |
| `mbs` | **1.000** | 8.516,5 | **96,91** | 78,9 | **27,19** | 1.504,5 | 80,70 | 112,0 `[109,0; 115,0]` |
| `mbs` | 599 | 8.305,0 | 94,51 | 90,8 | 16,16 | 962,5 | 83,30 | 96,0 `[91,5; 99,0]` |
| `mbs` | 348 | 7.823,6 | 89,03 | 99,7 | 9,43 | 611,0 | 84,38 | 81,5 `[78,2; 83,8]` |
| `mbs` | 200 | 7.414,4 | 84,37 | 114,0 | 5,28 | 396,5 | 86,21 | 67,0 `[65,2; 69,8]` |

**Nhận xét:** QEM giữ hình dạng tổng thể rất tốt tới điểm gãy (knee point) khoảng $200\text{–}300$ mặt trên `big_ben` (giữ $>98{,}5\%$ diện tích, giảm $2{,}6\times$ thời gian tính $\mathrm{Vis}$) và $600\text{–}1.000$ mặt trên `mbs` (giữ $94{,}5\%\text{–}96{,}9\%$ diện tích, giảm $2{,}5\text{–}4{,}2\times$ thời gian tính $\mathrm{Vis}$ và đưa kích thước bài toán vào vùng giải chính xác được của ILP ở TV2). Khi ép xuống dưới $350$ mặt trên `mbs`, các chi tiết dầm nối mảnh giữa ba tòa tháp bị co sập làm diện tích hụt $>10\%$, khiến bài toán phủ đánh giá quá lạc quan ($|S|_{95\%}$ giảm giả tạo xuống $67$).

## **7. Hạn chế của tầng hình học và hướng ghép nối**

* **Kiểm tra visibility tại trọng tâm mặt:** một mặt tam giác rất lớn sau giản lược quá mạnh có thể nhìn thấy ở trọng tâm nhưng bị che ở một góc đỉnh. Giữ kích thước mặt vừa phải ($600\text{–}2.500$ mặt) hạn chế sai số rời rạc này mà vẫn nhanh dưới $0{,}2\text{ s}$.
* **Chưa ghép chi phí đường bay ở bước sinh mẫu:** `geometry/` đánh giá chất lượng ứng viên qua $A_{\text{cov}}$ và $|S|$; tác động lên độ dài tour cuối cùng sẽ được đo đầy đủ khi chạy runner tích hợp của TV4 cùng `setcover/`, `routing/`, `tsp/` và `bircher/`.

## **8. Tài liệu tham khảo của phần này**

* Bircher, A., Alexis, K., Burri, M., Oettershagen, P., Omari, S., Mantel, T., & Siegwart, R. (2015). Structural inspection path planning via iterative viewpoint resampling with application to aerial robotics. *IEEE ICRA 2015*, pp. 6423–6430.
* Bircher, A. et al. (2016). Three-dimensional coverage path planning via viewpoint resampling and tour optimization for aerial robots. *Autonomous Robots*, 40(6), 1059–1078.
* Feng, C., Li, H., Gao, F., Shen, S., & Zhou, B. (2024). FC-Planner: A skeleton-guided planning framework for fast aerial coverage of complex 3D scenes. *IEEE ICRA 2024* (arXiv:2309.13882).
* Möller, T., & Trumbore, B. (1997). Fast, minimum storage ray-triangle intersection. *Journal of Graphics Tools*, 2(1), 21–28.
* MacDonald, J. D., & Booth, K. S. (1990). Heuristics for ray tracing using space subdivision. *The Visual Computer*, 6(3), 153–166. (Surface Area Heuristic — SAH)
* Garland, M., & Heckbert, P. S. (1997). Surface simplification using quadric error metrics. *ACM SIGGRAPH 1997*, pp. 209–216.
* Chvátal, V. (1979). A greedy heuristic for the set-covering problem. *Mathematics of Operations Research*, 4(3), 233–235.
